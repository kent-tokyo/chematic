use chematic_fp::bitvec::BitVec2048;
use chematic_fp::search::{FpType, PreparedFingerprintIndex};
use chematic_fp::snapshot_scan::{SnapshotScanOptions, scan_snapshot};
use chematic_fp::verified_snapshot::{
    VerifiedAccess, VerifiedAccessPolicy, VerifiedBatchLimits, VerifiedQuery, VerifiedSearchStats,
    VerifiedSnapshot,
};
use sha2::{Digest, Sha256};
use std::io::{self, Cursor, Write};

fn options(threshold: f64, k: usize) -> SnapshotScanOptions {
    SnapshotScanOptions {
        threshold,
        k,
        max_entries: 100,
        max_results: 100,
    }
}
fn expected_reads(stats: &VerifiedSearchStats, len: usize) -> usize {
    match stats.access {
        VerifiedAccess::None => 0,
        VerifiedAccess::Sequential => len,
        VerifiedAccess::Candidates => stats.population_candidates,
    }
}

/// Deterministic fingerprints with populations spread over 0..=~600, plus
/// exact duplicates so that score ties exercise ID ordering.
fn synthetic_fingerprints(n: usize) -> Vec<BitVec2048> {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut fps: Vec<BitVec2048> = Vec::with_capacity(n);
    for i in 0..n {
        if i % 7 == 3 {
            let copy = fps[i / 2].clone();
            fps.push(copy);
            continue;
        }
        let mut fp = BitVec2048::new();
        let bits = (next() % 600) as usize;
        for _ in 0..bits {
            fp.set((next() % 2048) as usize);
        }
        fps.push(fp);
    }
    fps
}

fn raw_snapshot(fps: &[BitVec2048]) -> Vec<u8> {
    let version = env!("CARGO_PKG_VERSION").as_bytes();
    let mut out = b"CHFPIDX1".to_vec();
    out.push(version.len() as u8);
    out.extend_from_slice(version);
    out.push(0); // Ecfp4
    out.extend_from_slice(&(fps.len() as u64).to_le_bytes());
    for fp in fps {
        out.extend_from_slice(&fp.to_le_bytes());
    }
    let digest = Sha256::digest(&out);
    out.extend_from_slice(&digest);
    out
}

fn snapshot(profile: FpType) -> (PreparedFingerprintIndex, Vec<u8>) {
    let molecules: Vec<_> = ["CCO", "C", "CCN", "c1ccccc1", "CCO", "N"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let index = PreparedFingerprintIndex::try_new(&molecules, profile).unwrap();
    let mut bytes = Vec::new();
    index.write_snapshot(&mut bytes).unwrap();
    (index, bytes)
}

#[test]
fn reusable_search_matches_verified_scan_for_all_profiles() {
    for profile in [
        FpType::Ecfp4,
        FpType::Ecfp6,
        FpType::Ecfp4Chiral,
        FpType::Fcfp4,
        FpType::Maccs,
        FpType::TopoPath,
        FpType::RdkitEcfp4,
    ] {
        let (index, bytes) = snapshot(profile);
        let mut handle = VerifiedSnapshot::open(Cursor::new(&bytes), profile, 100).unwrap();
        assert_eq!(handle.len(), index.len());
        assert!(!handle.is_empty());
        assert_eq!(handle.profile(), profile);
        for query in [
            BitVec2048::new(),
            chematic_fp::ecfp4(&chematic_smiles::parse("CCO").unwrap()),
        ] {
            for threshold in [0., 0.3, 0.7, 0.9, 1.] {
                for k in [0, 1, 2, 6, 10] {
                    let (got, stats) = handle.search(&query, options(threshold, k)).unwrap();
                    let expected =
                        scan_snapshot(bytes.as_slice(), profile, &query, options(threshold, k))
                            .unwrap();
                    assert_eq!(got.profile, expected.profile);
                    assert_eq!(got.entries_indexed, expected.entries_scanned);
                    assert_eq!(got.matching_count, expected.matching_count);
                    assert_eq!(got.hits, expected.hits, "{profile:?} {threshold} {k}");
                    assert_eq!(stats.matching_count, expected.matching_count);
                    assert_eq!(
                        stats.fingerprints_read,
                        expected_reads(&stats, handle.len())
                    );
                }
            }
        }
    }
}

#[test]
fn opening_and_searching_reject_invalid_inputs() {
    let (_, bytes) = snapshot(FpType::Ecfp4);
    assert!(VerifiedSnapshot::open(bytes.as_slice(), FpType::Maccs, 100).is_err());
    #[cfg(target_pointer_width = "64")]
    {
        let Err(err) =
            VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, u32::MAX as usize + 1)
        else {
            panic!("oversized entry limit accepted")
        };
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }
    assert!(VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, 5).is_err());
    for end in [0, 8, bytes.len() - 1, bytes.len() - 32] {
        assert!(VerifiedSnapshot::open(&bytes[..end], FpType::Ecfp4, 100).is_err());
    }
    let mut bad = bytes.clone();
    let n = bad.len();
    bad[n - 1] ^= 1;
    assert!(VerifiedSnapshot::open(bad.as_slice(), FpType::Ecfp4, 100).is_err());
    let mut trailing = bytes.clone();
    trailing.push(0);
    assert!(VerifiedSnapshot::open(trailing.as_slice(), FpType::Ecfp4, 100).is_err());
    let mut handle = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, 100).unwrap();
    for threshold in [f64::NAN, f64::INFINITY, -0.1, 1.1] {
        assert_eq!(
            handle
                .search(&BitVec2048::new(), options(threshold, 1))
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidInput
        );
    }
    assert!(
        handle
            .search(
                &BitVec2048::new(),
                SnapshotScanOptions {
                    max_entries: 1,
                    ..options(0., 1)
                }
            )
            .is_err()
    );
    assert!(
        handle
            .search(
                &BitVec2048::new(),
                SnapshotScanOptions {
                    max_results: 0,
                    ..options(0., 1)
                }
            )
            .is_err()
    );
}

#[test]
fn changing_source_file_does_not_change_the_private_verified_copy() {
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let mut source = tempfile::NamedTempFile::new().unwrap();
    source.write_all(&bytes).unwrap();
    source.flush().unwrap();
    let mut handle = VerifiedSnapshot::open(
        std::fs::File::open(source.path()).unwrap(),
        FpType::Ecfp4,
        100,
    )
    .unwrap();
    std::fs::write(source.path(), b"corrupted").unwrap();
    let query = chematic_fp::ecfp4(&chematic_smiles::parse("CCO").unwrap());
    let (actual, _) = handle.search(&query, options(1., 10)).unwrap();
    let expected = scan_snapshot(bytes.as_slice(), FpType::Ecfp4, &query, options(1., 10)).unwrap();
    assert_eq!(actual.hits, expected.hits);
    assert_eq!(actual.matching_count, expected.matching_count);
}

#[test]
fn empty_index_and_zero_result_limit_remain_valid() {
    let index = PreparedFingerprintIndex::try_new(&[], FpType::Ecfp4).unwrap();
    let mut bytes = Vec::new();
    index.write_snapshot(&mut bytes).unwrap();
    let mut handle = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, 0).unwrap();
    assert!(handle.is_empty());
    let (report, stats) = handle.search(&BitVec2048::new(), options(1., 0)).unwrap();
    assert!(report.hits.is_empty());
    assert_eq!(stats.fingerprints_read, 0);
}

#[test]
fn batch_matches_individual_search_and_reads_shared_candidates_once() {
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let mut handle = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, 100).unwrap();
    let a = chematic_fp::ecfp4(&chematic_smiles::parse("CCO").unwrap());
    let b = BitVec2048::new();
    let queries = [
        VerifiedQuery {
            fingerprint: &a,
            threshold: 1.,
            k: 1,
        },
        VerifiedQuery {
            fingerprint: &a,
            threshold: 0.7,
            k: 6,
        },
        VerifiedQuery {
            fingerprint: &b,
            threshold: 0.,
            k: 0,
        },
    ];
    let limits = VerifiedBatchLimits {
        max_queries: 3,
        max_results_per_query: 6,
        max_total_results: 7,
    };
    let batch = handle.search_batch(&queries, limits).unwrap();
    assert_eq!(batch.fingerprints_read, handle.len());
    assert_eq!(batch.union_candidates, handle.len());
    assert_eq!(batch.access, VerifiedAccess::Sequential);
    for (i, query) in queries.iter().enumerate() {
        let (single, stats) = handle
            .search(query.fingerprint, options(query.threshold, query.k))
            .unwrap();
        assert_eq!(batch.reports[i], single);
        assert_eq!(batch.candidates_per_query[i], stats.population_candidates);
    }
    assert!(handle.search_batch(&[], limits).is_err());
    assert!(
        handle
            .search_batch(
                &queries,
                VerifiedBatchLimits {
                    max_queries: 2,
                    ..limits
                }
            )
            .is_err()
    );
    assert!(
        handle
            .search_batch(
                &queries,
                VerifiedBatchLimits {
                    max_total_results: 6,
                    ..limits
                }
            )
            .is_err()
    );
    assert!(
        handle
            .search_batch(
                &[VerifiedQuery {
                    threshold: f64::NAN,
                    ..queries[0]
                }],
                limits
            )
            .is_err()
    );
}

#[test]
fn every_access_policy_returns_identical_results() {
    let n = 1_500; // several 256-entry read blocks plus a partial last block
    let fps = synthetic_fingerprints(n);
    let bytes = raw_snapshot(&fps);
    let mut handle = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, n).unwrap();
    assert_eq!(handle.access_policy(), VerifiedAccessPolicy::Auto);
    let queries: Vec<_> = [0usize, 3, 10, 500, 1_499]
        .iter()
        .map(|&i| fps[i].clone())
        .chain([BitVec2048::new()])
        .collect();
    let opts = |threshold, k| SnapshotScanOptions {
        threshold,
        k,
        max_entries: n,
        max_results: n,
    };
    let mut seen = std::collections::HashSet::new();
    for query in &queries {
        for threshold in [0.0, 0.3, 0.7, 0.9, 0.99, 1.0] {
            for k in [0, 1, 10, n] {
                let expected =
                    scan_snapshot(bytes.as_slice(), FpType::Ecfp4, query, opts(threshold, k))
                        .unwrap();
                for policy in [
                    VerifiedAccessPolicy::Auto,
                    VerifiedAccessPolicy::Sequential,
                    VerifiedAccessPolicy::Candidates,
                ] {
                    handle.set_access_policy(policy);
                    let (got, stats) = handle.search(query, opts(threshold, k)).unwrap();
                    assert_eq!(got.hits, expected.hits, "{policy:?} {threshold} {k}");
                    assert_eq!(got.matching_count, expected.matching_count);
                    assert_eq!(stats.fingerprints_read, expected_reads(&stats, n));
                    if policy == VerifiedAccessPolicy::Auto {
                        seen.insert(format!("{:?}", stats.access));
                        let dense = stats.population_candidates * 100 >= n * 90;
                        let want = match (stats.population_candidates, dense) {
                            (0, _) => VerifiedAccess::None,
                            (_, true) => VerifiedAccess::Sequential,
                            (_, false) => VerifiedAccess::Candidates,
                        };
                        assert_eq!(stats.access, want);
                    }
                }
            }
        }
    }
    assert!(
        seen.contains("Sequential") && seen.contains("Candidates"),
        "{seen:?}"
    );
}

#[test]
fn batch_auto_policy_uses_candidate_union_and_matches_single_searches() {
    let n = 1_500;
    let fps = synthetic_fingerprints(n);
    let bytes = raw_snapshot(&fps);
    let mut handle = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, n).unwrap();
    let limits = VerifiedBatchLimits {
        max_queries: 100,
        max_results_per_query: 10,
        max_total_results: 1_000,
    };
    for threshold in [0.7, 0.99, 1.0] {
        let few: Vec<_> = (0..2)
            .map(|i| VerifiedQuery {
                fingerprint: &fps[i * 11],
                threshold,
                k: 10,
            })
            .collect();
        let many: Vec<_> = (0..100)
            .map(|i| VerifiedQuery {
                fingerprint: &fps[i * 13],
                threshold,
                k: 10,
            })
            .collect();
        for queries in [&few, &many] {
            handle.set_access_policy(VerifiedAccessPolicy::Auto);
            let batch = handle.search_batch(queries, limits).unwrap();
            let dense = batch.union_candidates * 100 >= n * 90;
            assert_eq!(
                batch.access,
                if dense {
                    VerifiedAccess::Sequential
                } else {
                    VerifiedAccess::Candidates
                }
            );
            assert!(batch.union_candidates >= *batch.candidates_per_query.iter().max().unwrap());
            for policy in [
                VerifiedAccessPolicy::Sequential,
                VerifiedAccessPolicy::Candidates,
            ] {
                handle.set_access_policy(policy);
                let forced = handle.search_batch(queries, limits).unwrap();
                assert_eq!(forced.reports, batch.reports);
                assert_eq!(forced.candidates_per_query, batch.candidates_per_query);
                assert_eq!(forced.union_candidates, batch.union_candidates);
            }
            for (query, report) in queries.iter().zip(&batch.reports) {
                let expected = scan_snapshot(
                    bytes.as_slice(),
                    FpType::Ecfp4,
                    query.fingerprint,
                    SnapshotScanOptions {
                        threshold,
                        k: 10,
                        max_entries: n,
                        max_results: 10,
                    },
                )
                .unwrap();
                assert_eq!(report.hits, expected.hits);
                assert_eq!(report.matching_count, expected.matching_count);
            }
        }
    }
}

#[test]
fn verified_random_access_supports_portable_snapshots() {
    let molecules: Vec<_> = ["CCO", "C", "CCN"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let index = PreparedFingerprintIndex::try_new(&molecules, FpType::Ecfp4).unwrap();
    let mut portable = Vec::new();
    index.write_portable_snapshot(&mut portable).unwrap();
    let mut verified = VerifiedSnapshot::open(portable.as_slice(), FpType::Ecfp4, 3).unwrap();
    assert_eq!(verified.backing_file_len().unwrap(), portable.len() as u64);
    let query = chematic_fp::ecfp4(&molecules[0]);
    let expected =
        scan_snapshot(portable.as_slice(), FpType::Ecfp4, &query, options(0.0, 3)).unwrap();
    for policy in [
        VerifiedAccessPolicy::Auto,
        VerifiedAccessPolicy::Sequential,
        VerifiedAccessPolicy::Candidates,
    ] {
        verified.set_access_policy(policy);
        let (result, _) = verified.search(&query, options(0.0, 3)).unwrap();
        assert_eq!(result.hits, expected.hits);
        assert_eq!(result.matching_count, expected.matching_count);
    }
    let last = portable.len() - 1;
    portable[last] ^= 1;
    assert!(VerifiedSnapshot::open(portable.as_slice(), FpType::Ecfp4, 3).is_err());
}

#[test]
fn portable_variable_records_match_scan_across_blocks_and_policies() {
    let fps = synthetic_fingerprints(700);
    let version = env!("CARGO_PKG_VERSION").as_bytes();
    let mut bytes = b"CHFPIDX2".to_vec();
    bytes.push(version.len() as u8);
    bytes.extend_from_slice(version);
    bytes.push(0); // Ecfp4
    bytes.extend_from_slice(&0x0001_0309u32.to_le_bytes());
    bytes.extend_from_slice(&(fps.len() as u64).to_le_bytes());
    for fp in &fps {
        if fp.popcount() <= 127 {
            bytes.push(1);
            bytes.push(fp.popcount() as u8);
            for i in 0..2048 {
                if fp.get(i) {
                    bytes.extend_from_slice(&(i as u16).to_le_bytes());
                }
            }
        } else {
            bytes.push(0);
            bytes.extend_from_slice(&fp.to_le_bytes());
        }
    }
    bytes.extend_from_slice(&Sha256::digest(&bytes));
    let mut handle = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, fps.len()).unwrap();
    assert_eq!(handle.backing_file_len().unwrap(), bytes.len() as u64);
    for query in [&fps[0], &fps[3], &fps[257], &fps[699]] {
        for threshold in [0., 0.3, 0.7, 0.95, 1.] {
            let opts = SnapshotScanOptions {
                threshold,
                k: 10,
                max_entries: fps.len(),
                max_results: 10,
            };
            let expected = scan_snapshot(bytes.as_slice(), FpType::Ecfp4, query, opts).unwrap();
            for policy in [
                VerifiedAccessPolicy::Auto,
                VerifiedAccessPolicy::Sequential,
                VerifiedAccessPolicy::Candidates,
            ] {
                handle.set_access_policy(policy);
                let (got, stats) = handle.search(query, opts).unwrap();
                assert_eq!(got.hits, expected.hits, "{policy:?}, threshold={threshold}");
                assert_eq!(got.matching_count, expected.matching_count);
                assert_eq!(stats.fingerprints_read, expected_reads(&stats, fps.len()));
            }
        }
    }
    let queries = [
        VerifiedQuery {
            fingerprint: &fps[3],
            threshold: 0.7,
            k: 10,
        },
        VerifiedQuery {
            fingerprint: &fps[257],
            threshold: 0.95,
            k: 5,
        },
    ];
    let limits = VerifiedBatchLimits {
        max_queries: 2,
        max_results_per_query: 10,
        max_total_results: 15,
    };
    for policy in [
        VerifiedAccessPolicy::Sequential,
        VerifiedAccessPolicy::Candidates,
    ] {
        handle.set_access_policy(policy);
        let batch = handle.search_batch(&queries, limits).unwrap();
        for (query, report) in queries.iter().zip(&batch.reports) {
            let expected = scan_snapshot(
                bytes.as_slice(),
                FpType::Ecfp4,
                query.fingerprint,
                SnapshotScanOptions {
                    threshold: query.threshold,
                    k: query.k,
                    max_entries: fps.len(),
                    max_results: 10,
                },
            )
            .unwrap();
            assert_eq!(report.hits, expected.hits);
            assert_eq!(report.matching_count, expected.matching_count);
        }
    }
}

#[test]
fn empty_portable_snapshot_has_a_valid_private_backing_file() {
    let index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
    let mut bytes = Vec::new();
    index.write_portable_snapshot(&mut bytes).unwrap();
    let mut handle = VerifiedSnapshot::open(bytes.as_slice(), FpType::Ecfp4, 0).unwrap();
    assert_eq!(handle.backing_file_len().unwrap(), bytes.len() as u64);
    let (report, stats) = handle
        .search(
            &BitVec2048::new(),
            SnapshotScanOptions {
                threshold: 0.,
                k: 0,
                max_entries: 0,
                max_results: 0,
            },
        )
        .unwrap();
    assert!(report.hits.is_empty());
    assert_eq!(stats.fingerprints_read, 0);
}

#[test]
fn open_rejects_oversized_input_and_unrecognized_header() {
    let oversized = vec![0; 310];
    let error = match VerifiedSnapshot::open(oversized.as_slice(), FpType::Ecfp4, 0) {
        Ok(_) => panic!("oversized input accepted"),
        Err(error) => error,
    };
    assert_eq!(error.kind(), io::ErrorKind::InvalidData);
    assert_eq!(error.to_string(), "snapshot exceeds size limit");

    let unknown_header = [0u8; 8];
    let error = match VerifiedSnapshot::open(unknown_header.as_slice(), FpType::Ecfp4, 0) {
        Ok(_) => panic!("unknown header accepted"),
        Err(error) => error,
    };
    assert_eq!(error.kind(), io::ErrorKind::InvalidData);
    assert_eq!(
        error.to_string(),
        "verified random access requires CHFPIDX1"
    );
}
