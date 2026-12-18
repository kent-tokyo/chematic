use chematic_fp::bitvec::BitVec2048;
use chematic_fp::search::{FpType, PreparedFingerprintIndex};
use chematic_fp::snapshot_scan::{
    SnapshotScanOptions, scan_snapshot, scan_snapshot_batch, scan_snapshot_batch_file,
    scan_snapshot_file,
};
use std::io::{self, Cursor, Read};

fn molecules() -> Vec<chematic_core::Molecule> {
    ["CCO", "C", "CCN", "c1ccccc1", "CCO", "O", "N"]
        .into_iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect()
}
fn options(threshold: f64, k: usize) -> SnapshotScanOptions {
    SnapshotScanOptions {
        threshold,
        k,
        max_entries: 100,
        max_results: 100,
    }
}
fn snapshot(profile: FpType) -> (PreparedFingerprintIndex, Vec<u8>) {
    let index = PreparedFingerprintIndex::try_new(&molecules(), profile).unwrap();
    let mut bytes = Vec::new();
    index.write_snapshot(&mut bytes).unwrap();
    (index, bytes)
}

#[test]
fn streamed_search_matches_in_memory_across_profiles_thresholds_and_limits() {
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
        for query in [chematic_fp::ecfp4(&molecules()[0]), BitVec2048::new()] {
            for threshold in [0.0, 0.3, 0.7, 0.9, 1.0] {
                let full = index.search_fp_threshold(&query, threshold, index.len());
                for k in [0, 1, 2, 7, 20] {
                    let result =
                        scan_snapshot(bytes.as_slice(), profile, &query, options(threshold, k))
                            .unwrap();
                    assert_eq!(result.profile, profile);
                    assert_eq!(result.entries_scanned, index.len());
                    assert_eq!(result.matching_count, full.len());
                    assert_eq!(
                        result.hits,
                        index.search_fp_threshold(&query, threshold, k),
                        "{profile:?} {threshold} {k}"
                    );
                }
            }
        }
    }
}

#[test]
fn ties_preserve_original_ids_and_file_api_matches() {
    let (index, bytes) = snapshot(FpType::Ecfp4);
    let query = chematic_fp::ecfp4(&molecules()[0]);
    let mut file = tempfile::NamedTempFile::new().unwrap();
    std::io::Write::write_all(&mut file, &bytes).unwrap();
    let result = scan_snapshot_file(file.path(), FpType::Ecfp4, &query, options(1.0, 1)).unwrap();
    assert_eq!(result.matching_count, 2);
    assert_eq!(result.hits, vec![(0, 1.0)]);
    assert_eq!(result.hits, index.search_fp_threshold(&query, 1.0, 1));
}

#[test]
fn refuses_invalid_options_and_profile_mismatches() {
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let query = BitVec2048::new();
    for threshold in [f64::NAN, f64::INFINITY, -0.1, 1.1] {
        assert_eq!(
            scan_snapshot(
                bytes.as_slice(),
                FpType::Ecfp4,
                &query,
                options(threshold, 1)
            )
            .unwrap_err()
            .kind(),
            io::ErrorKind::InvalidInput
        );
    }
    let mut limits = options(0.5, 3);
    limits.max_results = 2;
    assert_eq!(
        scan_snapshot(bytes.as_slice(), FpType::Ecfp4, &query, limits)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    let mut limits = options(0.5, 3);
    limits.max_entries = 6;
    assert_eq!(
        scan_snapshot(bytes.as_slice(), FpType::Ecfp4, &query, limits)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(
        scan_snapshot(bytes.as_slice(), FpType::Maccs, &query, options(0.0, 3))
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );
}

#[test]
fn verifies_integrity_and_rejects_truncation_even_with_zero_hits() {
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let query = BitVec2048::new();
    let check = |data: &[u8]| scan_snapshot(data, FpType::Ecfp4, &query, options(1.0, 0));
    for length in [
        0,
        7,
        9,
        12,
        bytes.len() - 1,
        bytes.len() - 32,
        bytes.len() - 33,
    ] {
        assert!(
            check(&bytes[..length]).is_err(),
            "accepted truncated length {length}"
        );
    }
    let mut bad = bytes.clone();
    bad[0] ^= 1;
    assert!(check(&bad).is_err());
    let mut bad = bytes.clone();
    bad[9] ^= 1;
    assert!(check(&bad).is_err());
    let mut bad = bytes.clone();
    let pos = 9 + usize::from(bad[8]);
    bad[pos] = 255;
    assert!(check(&bad).is_err());
    let mut bad = bytes.clone();
    let pos = bad.len() - 33;
    bad[pos] ^= 1;
    assert!(check(&bad).is_err());
    let mut bad = bytes.clone();
    let pos = bad.len() - 1;
    bad[pos] ^= 1;
    assert!(check(&bad).is_err());
    let mut bad = bytes.clone();
    bad.push(0);
    assert!(check(&bad).is_err());
}

struct Short<R>(R);
impl<R: Read> Read for Short<R> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        let n = bytes.len().min(3);
        self.0.read(&mut bytes[..n])
    }
}
struct Broken;
impl Read for Broken {
    fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
        Err(io::Error::other("read failed"))
    }
}

#[test]
fn handles_short_reads_and_propagates_io_errors() {
    let (index, bytes) = snapshot(FpType::Ecfp4);
    let query = chematic_fp::ecfp4(&molecules()[0]);
    let result = scan_snapshot(
        Short(Cursor::new(bytes)),
        FpType::Ecfp4,
        &query,
        options(0.0, 7),
    )
    .unwrap();
    assert_eq!(result.hits, index.search_fp_threshold(&query, 0.0, 7));
    assert_eq!(
        scan_snapshot(Broken, FpType::Ecfp4, &query, options(0.0, 1))
            .unwrap_err()
            .kind(),
        io::ErrorKind::Other
    );
}

#[test]
fn handles_empty_snapshot_and_empty_query() {
    let index = PreparedFingerprintIndex::try_new(&[], FpType::Ecfp4).unwrap();
    let mut bytes = Vec::new();
    index.write_snapshot(&mut bytes).unwrap();
    let result = scan_snapshot(
        bytes.as_slice(),
        FpType::Ecfp4,
        &BitVec2048::new(),
        options(1.0, 5),
    )
    .unwrap();
    assert_eq!(result.entries_scanned, 0);
    assert_eq!(result.matching_count, 0);
    assert!(result.hits.is_empty());
}

#[test]
fn sorted_snapshot_and_threshold_boundaries_match_on_a_larger_corpus() {
    let base = molecules();
    let db: Vec<_> = (0..4101).map(|i| base[i % base.len()].clone()).collect();
    let index = PreparedFingerprintIndex::try_new(&db, FpType::Ecfp4).unwrap();
    let sorted = index.clone().into_population_sorted();
    let mut bytes = Vec::new();
    sorted.write_snapshot(&mut bytes).unwrap();
    let query = chematic_fp::ecfp4(&base[2]);
    let scores = index.search_fp_threshold(&query, 0.0, db.len());
    for score in scores.iter().take(50).map(|hit| hit.1) {
        for threshold in [score.next_down(), score, score.next_up()] {
            if !(0.0..=1.0).contains(&threshold) {
                continue;
            }
            for k in [1, 10, 100] {
                let limits = SnapshotScanOptions {
                    threshold,
                    k,
                    max_entries: db.len(),
                    max_results: 100,
                };
                let result =
                    scan_snapshot(bytes.as_slice(), FpType::Ecfp4, &query, limits).unwrap();
                assert_eq!(result.hits, index.search_fp_threshold(&query, threshold, k));
                assert_eq!(
                    result.matching_count,
                    index.search_fp_threshold(&query, threshold, db.len()).len()
                );
            }
        }
    }
}

#[test]
fn forged_huge_count_is_rejected_before_result_allocation() {
    let (_, mut bytes) = snapshot(FpType::Ecfp4);
    let count_offset = 10 + usize::from(bytes[8]);
    bytes[count_offset..count_offset + 8].copy_from_slice(&u64::MAX.to_le_bytes());
    let limits = SnapshotScanOptions {
        threshold: 0.0,
        k: 1,
        max_entries: 7,
        max_results: 1,
    };
    assert!(scan_snapshot(bytes.as_slice(), FpType::Ecfp4, &BitVec2048::new(), limits).is_err());
}

#[test]
fn zero_fingerprints_use_the_existing_empty_set_tanimoto_convention() {
    let empty = chematic_core::MoleculeBuilder::new().build();
    let db = vec![empty.clone(), molecules()[0].clone(), empty];
    let index = PreparedFingerprintIndex::try_new(&db, FpType::Ecfp4).unwrap();
    let mut bytes = Vec::new();
    index.write_snapshot(&mut bytes).unwrap();
    let query = BitVec2048::new();
    let result = scan_snapshot(bytes.as_slice(), FpType::Ecfp4, &query, options(1.0, 5)).unwrap();
    assert_eq!(result.matching_count, 2);
    assert_eq!(result.hits, vec![(0, 1.0), (2, 1.0)]);
    assert_eq!(result.hits, index.search_fp_threshold(&query, 1.0, 5));
}

#[test]
fn batch_results_match_individual_searches_in_one_pass() {
    let (index, bytes) = snapshot(FpType::Ecfp4);
    let db = molecules();
    let queries = vec![
        chematic_fp::ecfp4(&db[0]),
        chematic_fp::ecfp4(&db[2]),
        BitVec2048::new(),
    ];
    for threshold in [0.0, 0.7, 1.0] {
        for k in [0, 1, 4, 10] {
            let reports = scan_snapshot_batch(
                bytes.as_slice(),
                FpType::Ecfp4,
                &queries,
                options(threshold, k),
                3,
                30,
            )
            .unwrap();
            assert_eq!(reports.len(), queries.len());
            for (query, report) in queries.iter().zip(reports) {
                assert_eq!(report.hits, index.search_fp_threshold(query, threshold, k));
                assert_eq!(
                    report.matching_count,
                    index
                        .search_fp_threshold(query, threshold, index.len())
                        .len()
                );
            }
        }
    }
    let mut file = tempfile::NamedTempFile::new().unwrap();
    std::io::Write::write_all(&mut file, &bytes).unwrap();
    let reports =
        scan_snapshot_batch_file(file.path(), FpType::Ecfp4, &queries, options(0.7, 4), 3, 12)
            .unwrap();
    assert_eq!(reports.len(), 3);
}

#[test]
fn batch_limits_and_integrity_are_enforced_before_returning_any_report() {
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let queries = vec![BitVec2048::new(), BitVec2048::new()];
    assert_eq!(
        scan_snapshot_batch(bytes.as_slice(), FpType::Ecfp4, &[], options(0.0, 1), 2, 2)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        scan_snapshot_batch(
            bytes.as_slice(),
            FpType::Ecfp4,
            &queries,
            options(0.0, 1),
            1,
            2
        )
        .unwrap_err()
        .kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(
        scan_snapshot_batch(
            bytes.as_slice(),
            FpType::Ecfp4,
            &queries,
            options(0.0, 2),
            2,
            3
        )
        .unwrap_err()
        .kind(),
        io::ErrorKind::InvalidInput
    );
    let limits = SnapshotScanOptions {
        threshold: 0.0,
        k: usize::MAX,
        max_entries: 100,
        max_results: usize::MAX,
    };
    assert_eq!(
        scan_snapshot_batch(
            bytes.as_slice(),
            FpType::Ecfp4,
            &queries,
            limits,
            2,
            usize::MAX
        )
        .unwrap_err()
        .kind(),
        io::ErrorKind::InvalidInput
    );
    let mut corrupt = bytes.clone();
    let pos = corrupt.len() - 1;
    corrupt[pos] ^= 1;
    assert!(
        scan_snapshot_batch(
            corrupt.as_slice(),
            FpType::Ecfp4,
            &queries,
            options(0.0, 0),
            2,
            0
        )
        .is_err()
    );
}

#[test]
fn batch_reads_snapshot_bytes_only_once() {
    struct CountRead<R> {
        inner: R,
        count: std::rc::Rc<std::cell::Cell<usize>>,
    }
    impl<R: Read> Read for CountRead<R> {
        fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
            let count = self.inner.read(bytes)?;
            self.count.set(self.count.get() + count);
            Ok(count)
        }
    }
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let observed = std::rc::Rc::new(std::cell::Cell::new(0));
    let input = CountRead {
        inner: Cursor::new(&bytes),
        count: observed.clone(),
    };
    let queries = vec![BitVec2048::new(), chematic_fp::ecfp4(&molecules()[0])];
    scan_snapshot_batch(input, FpType::Ecfp4, &queries, options(0.0, 2), 2, 4).unwrap();
    assert_eq!(observed.get(), bytes.len());
}

#[test]
fn mixed_snapshot_queries_match_individual_scans_and_retain_query_order() {
    use chematic_fp::snapshot_scan::{SnapshotMixedLimits, SnapshotQuery, scan_snapshot_mixed};
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let a = chematic_fp::ecfp4(&molecules()[0]);
    let b = BitVec2048::new();
    let inputs = [
        SnapshotQuery {
            fingerprint: &a,
            threshold: 1.0,
            k: 1,
        },
        SnapshotQuery {
            fingerprint: &b,
            threshold: 0.0,
            k: 3,
        },
        SnapshotQuery {
            fingerprint: &a,
            threshold: 0.7,
            k: 0,
        },
        SnapshotQuery {
            fingerprint: &a,
            threshold: 0.3,
            k: 9,
        },
    ];
    let limits = SnapshotMixedLimits {
        max_entries: 100,
        max_queries: 4,
        max_results_per_query: 10,
        max_total_results: 13,
    };
    let reports = scan_snapshot_mixed(bytes.as_slice(), FpType::Ecfp4, &inputs, limits).unwrap();
    for (input, report) in inputs.iter().zip(reports) {
        let expected = scan_snapshot(
            bytes.as_slice(),
            FpType::Ecfp4,
            input.fingerprint,
            options(input.threshold, input.k),
        )
        .unwrap();
        assert_eq!(report, expected);
    }
    let mut file = tempfile::NamedTempFile::new().unwrap();
    std::io::Write::write_all(&mut file, &bytes).unwrap();
    let from_file = chematic_fp::snapshot_scan::scan_snapshot_mixed_file(
        file.path(),
        FpType::Ecfp4,
        &inputs,
        limits,
    )
    .unwrap();
    let (with_stats, stats) = chematic_fp::snapshot_scan::scan_snapshot_mixed_with_stats_file(
        file.path(),
        FpType::Ecfp4,
        &inputs,
        limits,
    )
    .unwrap();
    assert_eq!(from_file, with_stats);
    assert_eq!(stats.len(), inputs.len());
    let missing = std::path::Path::new("/this/path/does/not/exist");
    assert!(
        chematic_fp::snapshot_scan::scan_snapshot_mixed_file(
            missing,
            FpType::Ecfp4,
            &inputs,
            limits
        )
        .is_err()
    );
}

#[test]
fn mixed_snapshot_rejects_invalid_limits_and_corruption_without_results() {
    use chematic_fp::snapshot_scan::{SnapshotMixedLimits, SnapshotQuery, scan_snapshot_mixed};
    let (_, mut bytes) = snapshot(FpType::Ecfp4);
    let a = BitVec2048::new();
    let valid = SnapshotQuery {
        fingerprint: &a,
        threshold: 0.7,
        k: 2,
    };
    let limits = SnapshotMixedLimits {
        max_entries: 100,
        max_queries: 2,
        max_results_per_query: 3,
        max_total_results: 4,
    };
    assert!(scan_snapshot_mixed(bytes.as_slice(), FpType::Ecfp4, &[], limits).is_err());
    assert!(scan_snapshot_mixed(bytes.as_slice(), FpType::Ecfp4, &[valid; 3], limits).is_err());
    assert!(
        scan_snapshot_mixed(
            bytes.as_slice(),
            FpType::Ecfp4,
            &[valid, SnapshotQuery { k: 3, ..valid }],
            limits
        )
        .is_err()
    );
    assert!(
        scan_snapshot_mixed(
            bytes.as_slice(),
            FpType::Ecfp4,
            &[SnapshotQuery {
                threshold: f64::NAN,
                ..valid
            }],
            limits
        )
        .is_err()
    );
    assert!(
        scan_snapshot_mixed(
            bytes.as_slice(),
            FpType::Ecfp4,
            &[
                SnapshotQuery {
                    k: usize::MAX,
                    ..valid
                },
                valid
            ],
            limits
        )
        .is_err()
    );
    let last = bytes.len() - 1;
    bytes[last] ^= 1;
    assert!(scan_snapshot_mixed(bytes.as_slice(), FpType::Ecfp4, &[valid], limits).is_err());
}

#[test]
fn mixed_snapshot_stats_count_population_rejections_and_actual_comparisons() {
    use chematic_fp::snapshot_scan::{
        SnapshotMixedLimits, SnapshotQuery, scan_snapshot_mixed_with_stats,
    };
    let (_, bytes) = snapshot(FpType::Ecfp4);
    let query = BitVec2048::new();
    let inputs = [
        SnapshotQuery {
            fingerprint: &query,
            threshold: 1.0,
            k: 0,
        },
        SnapshotQuery {
            fingerprint: &query,
            threshold: 0.0,
            k: 2,
        },
    ];
    let limits = SnapshotMixedLimits {
        max_entries: 100,
        max_queries: 2,
        max_results_per_query: 2,
        max_total_results: 2,
    };
    let (reports, stats) =
        scan_snapshot_mixed_with_stats(bytes.as_slice(), FpType::Ecfp4, &inputs, limits).unwrap();
    assert_eq!(stats[0].population_rejected, 7);
    assert_eq!(stats[0].exact_comparisons, 0);
    assert_eq!(stats[0].matches, 0);
    assert_eq!(stats[1].population_rejected, 0);
    assert_eq!(stats[1].exact_comparisons, 7);
    assert_eq!(stats[1].matches, 7);
    for (report, stat) in reports.iter().zip(stats) {
        assert_eq!(
            stat.population_rejected + stat.exact_comparisons,
            stat.entries
        );
        assert_eq!(stat.matches, report.matching_count);
    }
}

#[test]
fn mixed_file_api_agrees_for_all_profiles() {
    use chematic_fp::snapshot_scan::{
        SnapshotMixedLimits, SnapshotQuery, scan_snapshot_mixed_with_stats_file,
    };
    let zero = BitVec2048::new();
    let limits = SnapshotMixedLimits {
        max_entries: 100,
        max_queries: 1,
        max_results_per_query: 4,
        max_total_results: 4,
    };
    for profile in [
        FpType::Ecfp4,
        FpType::Ecfp6,
        FpType::Ecfp4Chiral,
        FpType::Fcfp4,
        FpType::Maccs,
        FpType::TopoPath,
        FpType::RdkitEcfp4,
    ] {
        let (_, bytes) = snapshot(profile);
        let mut file = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(&mut file, &bytes).unwrap();
        let query = SnapshotQuery {
            fingerprint: &zero,
            threshold: 0.0,
            k: 4,
        };
        let (reports, stats) =
            scan_snapshot_mixed_with_stats_file(file.path(), profile, &[query], limits).unwrap();
        assert_eq!(
            reports[0],
            scan_snapshot(bytes.as_slice(), profile, &zero, options(0.0, 4)).unwrap()
        );
        assert_eq!(stats[0].exact_comparisons, 7);
    }
}

#[test]
fn mixed_stats_never_return_partial_reports_on_bad_stream() {
    use chematic_fp::snapshot_scan::{
        SnapshotMixedLimits, SnapshotQuery, scan_snapshot_mixed_with_stats,
    };
    let (_, mut bytes) = snapshot(FpType::Ecfp4);
    let query = BitVec2048::new();
    let requests = [SnapshotQuery {
        fingerprint: &query,
        threshold: 0.0,
        k: 2,
    }];
    let limits = SnapshotMixedLimits {
        max_entries: 100,
        max_queries: 1,
        max_results_per_query: 2,
        max_total_results: 2,
    };
    bytes.pop();
    assert!(
        scan_snapshot_mixed_with_stats(bytes.as_slice(), FpType::Ecfp4, &requests, limits).is_err()
    );
    let invalid = [SnapshotQuery {
        threshold: f64::NAN,
        ..requests[0]
    }];
    assert_eq!(
        scan_snapshot_mixed_with_stats(Broken, FpType::Ecfp4, &invalid, limits)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidInput
    );
}

#[test]
fn incompatible_snapshot_errors_identify_both_versions() {
    let (_, mut bytes) = snapshot(FpType::Ecfp4);
    let len = bytes[8] as usize;
    bytes[9..9 + len].fill(b'X');
    let saved = "X".repeat(len);
    let load_error = PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), 100).unwrap_err();
    let scan_error = scan_snapshot(
        bytes.as_slice(),
        FpType::Ecfp4,
        &BitVec2048::new(),
        options(0.7, 1),
    )
    .unwrap_err();
    for error in [load_error, scan_error] {
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        let message = error.to_string();
        assert!(message.contains(&saved));
        assert!(message.contains(env!("CARGO_PKG_VERSION")));
        assert!(message.contains("rebuild"));
    }
}

#[test]
fn snapshot_header_diagnostics_are_bounded_and_unverified() {
    use chematic_fp::search::inspect_snapshot_header;
    let (_, data) = snapshot(FpType::Ecfp4);
    let mut cursor = Cursor::new(&data);
    let info = inspect_snapshot_header(&mut cursor).unwrap();
    assert_eq!(info.format_version, 1);
    assert_eq!(info.producer_version, env!("CARGO_PKG_VERSION"));
    assert_eq!(info.profile, FpType::Ecfp4);
    assert_eq!(info.entries, 7);
    assert!(info.version_compatible);
    assert_eq!(
        cursor.position() as usize,
        8 + 1 + info.producer_version.len() + 1 + 8
    );
    // Header inspection does not claim to validate trailing data or checksum.
    let header_len = cursor.position() as usize;
    assert_eq!(inspect_snapshot_header(&data[..header_len]).unwrap(), info);
    for end in 0..header_len {
        assert!(
            inspect_snapshot_header(&data[..end]).is_err(),
            "truncated at {end}"
        );
    }
    let mut other = data.clone();
    other[9] = b'X';
    assert!(
        !inspect_snapshot_header(other.as_slice())
            .unwrap()
            .version_compatible
    );
    let mut unknown_profile = data.clone();
    unknown_profile[9 + info.producer_version.len()] = 255;
    assert!(inspect_snapshot_header(unknown_profile.as_slice()).is_err());
    let mut invalid_utf8 = data.clone();
    invalid_utf8[9] = 255;
    assert!(inspect_snapshot_header(invalid_utf8.as_slice()).is_err());
}

#[test]
fn portable_snapshot_roundtrips_profiles_and_rejects_unknown_algorithm_epochs() {
    use chematic_fp::search::inspect_snapshot_header;
    use sha2::{Digest, Sha256};
    for profile in [
        FpType::Ecfp4,
        FpType::Ecfp6,
        FpType::Ecfp4Chiral,
        FpType::Fcfp4,
        FpType::Maccs,
        FpType::TopoPath,
        FpType::RdkitEcfp4,
    ] {
        let (index, _) = snapshot(profile);
        let mut data = Vec::new();
        index.write_portable_snapshot(&mut data).unwrap();
        let info = inspect_snapshot_header(data.as_slice()).unwrap();
        assert_eq!(info.format_version, 2);
        assert!(info.version_compatible);
        assert!(info.algorithm_epoch.is_some());
        let query = chematic_fp::ecfp4(&molecules()[0]);
        let loaded = PreparedFingerprintIndex::read_snapshot(data.as_slice(), 100).unwrap();
        assert_eq!(
            index.search_fp_threshold(&query, 0.3, 10),
            loaded.search_fp_threshold(&query, 0.3, 10)
        );
        for threshold in [0.0, 0.3, 0.7, 1.0] {
            for k in [0, 1, 7, 10] {
                let actual =
                    scan_snapshot(data.as_slice(), profile, &query, options(threshold, k)).unwrap();
                assert_eq!(actual.hits, index.search_fp_threshold(&query, threshold, k));
                assert_eq!(
                    actual.matching_count,
                    index
                        .search_fp_threshold(&query, threshold, index.len())
                        .len()
                );
            }
        }
        // A different producer version is allowed only with the same epoch.
        let mut different_producer = data.clone();
        different_producer[9] = b'X';
        let checksum_start = different_producer.len() - 32;
        let hash = Sha256::digest(&different_producer[..checksum_start]);
        different_producer[checksum_start..].copy_from_slice(&hash);
        assert!(
            inspect_snapshot_header(different_producer.as_slice())
                .unwrap()
                .version_compatible
        );
        assert!(
            PreparedFingerprintIndex::read_snapshot(different_producer.as_slice(), 100).is_ok()
        );
        let mut bad_epoch = data.clone();
        bad_epoch[10 + info.producer_version.len()] ^= 0x80;
        assert!(
            !inspect_snapshot_header(bad_epoch.as_slice())
                .unwrap()
                .version_compatible
        );
        assert!(PreparedFingerprintIndex::read_snapshot(bad_epoch.as_slice(), 100).is_err());
        assert!(scan_snapshot(bad_epoch.as_slice(), profile, &query, options(0.7, 1)).is_err());
        let mut corrupt = data.clone();
        let last = corrupt.len() - 1;
        corrupt[last] ^= 1;
        assert!(PreparedFingerprintIndex::read_snapshot(corrupt.as_slice(), 100).is_err());
        assert!(scan_snapshot(corrupt.as_slice(), profile, &query, options(0.7, 0)).is_err());
        assert!(PreparedFingerprintIndex::read_snapshot(&data[..data.len() - 1], 100).is_err());
        assert!(PreparedFingerprintIndex::read_snapshot(data.as_slice(), 6).is_err());
    }
}

#[test]
fn migration_verifies_legacy_input_before_writing_and_preserves_search() {
    use chematic_fp::search::{inspect_snapshot_header, migrate_legacy_snapshot};
    let (index, source) = snapshot(FpType::Ecfp4);
    let mut output = Vec::new();
    migrate_legacy_snapshot(source.as_slice(), &mut output, 7).unwrap();
    assert_eq!(
        inspect_snapshot_header(output.as_slice())
            .unwrap()
            .format_version,
        2
    );
    let restored = PreparedFingerprintIndex::read_snapshot(output.as_slice(), 7).unwrap();
    for query in [chematic_fp::ecfp4(&molecules()[0]), BitVec2048::new()] {
        for threshold in [0.0, 0.3, 0.7, 1.0] {
            assert_eq!(
                index.search_fp_threshold(&query, threshold, 7),
                restored.search_fp_threshold(&query, threshold, 7)
            );
        }
    }
    let mut damaged = source.clone();
    let end = damaged.len() - 1;
    damaged[end] ^= 1;
    for invalid in [
        damaged.as_slice(),
        &source[..source.len() - 1],
        output.as_slice(),
    ] {
        let mut destination = Vec::new();
        assert!(migrate_legacy_snapshot(invalid, &mut destination, 7).is_err());
        assert!(destination.is_empty());
    }
    let mut destination = Vec::new();
    assert!(migrate_legacy_snapshot(source.as_slice(), &mut destination, 6).is_err());
    assert!(destination.is_empty());
}

#[test]
fn cross_version_legacy_migration_requires_exact_rebuilt_fingerprints() {
    use chematic_fp::search::{migrate_legacy_snapshot_against, verify_legacy_snapshot_against};
    use sha2::{Digest, Sha256};
    for profile in [
        FpType::Ecfp4,
        FpType::Ecfp6,
        FpType::Ecfp4Chiral,
        FpType::Fcfp4,
        FpType::Maccs,
        FpType::TopoPath,
        FpType::RdkitEcfp4,
    ] {
        let (index, mut source) = snapshot(profile);
        let len = source[8] as usize;
        source[9..9 + len].fill(b'1');
        let end = source.len() - 32;
        let digest = Sha256::digest(&source[..end]);
        source[end..].copy_from_slice(&digest);
        let producer = "1".repeat(len);
        assert_eq!(
            verify_legacy_snapshot_against(source.as_slice(), &index, 7).unwrap(),
            producer
        );
        let mut migrated = Vec::new();
        assert_eq!(
            migrate_legacy_snapshot_against(source.as_slice(), &mut migrated, &index, 7).unwrap(),
            producer
        );
        let new_index = PreparedFingerprintIndex::read_snapshot(migrated.as_slice(), 7).unwrap();
        for query in [chematic_fp::ecfp4(&molecules()[0]), BitVec2048::new()] {
            for threshold in [0.0, 0.3, 0.7, 1.0] {
                assert_eq!(
                    index.search_fp_threshold(&query, threshold, 7),
                    new_index.search_fp_threshold(&query, threshold, 7)
                );
            }
        }
        let mut different = source.clone();
        different[9 + len + 1 + 8] ^= 1;
        let end = different.len() - 32;
        let digest = Sha256::digest(&different[..end]);
        different[end..].copy_from_slice(&digest);
        let mut output = Vec::new();
        assert!(
            migrate_legacy_snapshot_against(different.as_slice(), &mut output, &index, 7).is_err()
        );
        assert!(output.is_empty());
        let mut damaged = source.clone();
        let last = damaged.len() - 1;
        damaged[last] ^= 1;
        assert!(verify_legacy_snapshot_against(damaged.as_slice(), &index, 7).is_err());
        assert!(verify_legacy_snapshot_against(&source[..source.len() - 1], &index, 7).is_err());
        assert!(verify_legacy_snapshot_against(source.as_slice(), &index, 6).is_err());
        let other = PreparedFingerprintIndex::try_new(&molecules()[..6], profile).unwrap();
        assert!(verify_legacy_snapshot_against(source.as_slice(), &other, 7).is_err());
    }
}

#[test]
fn portable_mixed_queries_match_in_memory_and_report_valid_statistics() {
    use chematic_fp::snapshot_scan::{
        SnapshotMixedLimits, SnapshotQuery, scan_snapshot_mixed_with_stats,
    };
    let (index, _) = snapshot(FpType::Ecfp4);
    let mut data = Vec::new();
    index.write_portable_snapshot(&mut data).unwrap();
    let q1 = chematic_fp::ecfp4(&molecules()[0]);
    let q2 = BitVec2048::new();
    let queries = [
        SnapshotQuery {
            fingerprint: &q1,
            threshold: 0.7,
            k: 3,
        },
        SnapshotQuery {
            fingerprint: &q2,
            threshold: 0.0,
            k: 5,
        },
    ];
    let limits = SnapshotMixedLimits {
        max_entries: 7,
        max_queries: 2,
        max_results_per_query: 5,
        max_total_results: 8,
    };
    let (reports, stats) =
        scan_snapshot_mixed_with_stats(data.as_slice(), FpType::Ecfp4, &queries, limits).unwrap();
    for ((query, report), stat) in queries.iter().zip(reports).zip(stats) {
        assert_eq!(
            report.hits,
            index.search_fp_threshold(query.fingerprint, query.threshold, query.k)
        );
        assert_eq!(stat.entries, 7);
        assert_eq!(stat.matches, report.matching_count);
        assert_eq!(stat.exact_comparisons + stat.population_rejected, 7);
    }
    let mut corrupted = data.clone();
    let end = corrupted.len() - 1;
    corrupted[end] ^= 1;
    assert!(
        scan_snapshot_mixed_with_stats(corrupted.as_slice(), FpType::Ecfp4, &queries, limits)
            .is_err()
    );
}

#[test]
fn trusted_receipt_reopens_only_the_verified_legacy_file() {
    use chematic_fp::search::{LegacySnapshotReceipt, certify_legacy_snapshot_against};
    use sha2::{Digest, Sha256};
    let (index, mut legacy) = snapshot(FpType::Ecfp4);
    let version_len = legacy[8] as usize;
    legacy[9] = b'X';
    let end = legacy.len() - 32;
    let checksum = Sha256::digest(&legacy[..end]);
    legacy[end..].copy_from_slice(&checksum);
    assert!(PreparedFingerprintIndex::read_snapshot(legacy.as_slice(), 7).is_err());
    let receipt = certify_legacy_snapshot_against(legacy.as_slice(), &index, 7).unwrap();
    let json = serde_json::to_vec(&receipt).unwrap();
    let receipt: LegacySnapshotReceipt = serde_json::from_slice(&json).unwrap();
    let restored =
        PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(legacy.as_slice(), 7, &receipt)
            .unwrap();
    for query in [chematic_fp::ecfp4(&molecules()[0]), BitVec2048::new()] {
        for threshold in [0.0, 0.3, 0.7, 1.0] {
            assert_eq!(
                restored.search_fp_threshold(&query, threshold, 7),
                index.search_fp_threshold(&query, threshold, 7)
            );
        }
    }
    assert!(
        PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(legacy.as_slice(), 6, &receipt)
            .is_err()
    );
    let mut other = legacy.clone();
    other[9 + version_len + 1 + 8] ^= 1;
    let end = other.len() - 32;
    let checksum = Sha256::digest(&other[..end]);
    other[end..].copy_from_slice(&checksum);
    assert!(
        PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(other.as_slice(), 7, &receipt)
            .is_err()
    );
    assert!(
        PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(
            &legacy[..legacy.len() - 1],
            7,
            &receipt
        )
        .is_err()
    );
    let mut wrong_receipt: serde_json::Value = serde_json::from_slice(&json).unwrap();
    wrong_receipt["algorithm_epoch"] = 0.into();
    let wrong: LegacySnapshotReceipt = serde_json::from_value(wrong_receipt).unwrap();
    assert!(
        PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(legacy.as_slice(), 7, &wrong)
            .is_err()
    );
    let mut portable = Vec::new();
    index.write_portable_snapshot(&mut portable).unwrap();
    assert!(
        PreparedFingerprintIndex::read_legacy_snapshot_with_receipt(
            portable.as_slice(),
            7,
            &receipt
        )
        .is_err()
    );
}
