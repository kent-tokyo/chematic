use chematic_fp::bitvec::BitVec2048;
use chematic_fp::search::{FpType, PreparedFingerprintIndex};
use chematic_fp::snapshot_scan::{SnapshotScanOptions, scan_snapshot};
use chematic_fp::verified_snapshot::VerifiedSnapshot;
use std::io::{self, Cursor, Write};

fn options(threshold: f64, k: usize) -> SnapshotScanOptions {
    SnapshotScanOptions {
        threshold,
        k,
        max_entries: 100,
        max_results: 100,
    }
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
                    assert_eq!(stats.fingerprints_read, stats.population_candidates);
                    assert!(stats.fingerprints_read <= handle.len());
                }
            }
        }
    }
}

#[test]
fn opening_and_searching_reject_invalid_inputs() {
    let (_, bytes) = snapshot(FpType::Ecfp4);
    assert!(VerifiedSnapshot::open(bytes.as_slice(), FpType::Maccs, 100).is_err());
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
    use chematic_fp::verified_snapshot::{VerifiedBatchLimits, VerifiedQuery};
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
