use chematic_fp::bitvec::BitVec2048;
use chematic_fp::disk_segmented::{SegmentedScanOptions, scan_segment_files, scan_segments};
use chematic_fp::search::{FpType, PreparedFingerprintIndex};
use std::io::{self, Cursor, Write};

fn opts(t: f64, k: usize) -> SegmentedScanOptions {
    SegmentedScanOptions {
        threshold: t,
        k,
        max_entries: 100,
        max_results: 100,
        max_segments: 10,
        max_queries: 10,
        max_total_results: 1000,
    }
}
fn molecules() -> Vec<chematic_core::Molecule> {
    ["CCO", "C", "CCN", "c1ccccc1", "CCO", "O", "N"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect()
}
fn snapshot(mols: &[chematic_core::Molecule], profile: FpType) -> Vec<u8> {
    let mut bytes = Vec::new();
    PreparedFingerprintIndex::try_new(mols, profile)
        .unwrap()
        .write_snapshot(&mut bytes)
        .unwrap();
    bytes
}
#[test]
fn segments_match_in_memory_search_for_all_profiles_and_boundaries() {
    let mols = molecules();
    for profile in [
        FpType::Ecfp4,
        FpType::Ecfp6,
        FpType::Ecfp4Chiral,
        FpType::Fcfp4,
        FpType::Maccs,
        FpType::TopoPath,
        FpType::RdkitEcfp4,
    ] {
        let index = PreparedFingerprintIndex::try_new(&mols, profile).unwrap();
        let parts = [
            snapshot(&mols[..2], profile),
            snapshot(&[], profile),
            snapshot(&mols[2..5], profile),
            snapshot(&mols[5..], profile),
        ];
        let queries = [chematic_fp::ecfp4(&mols[0]), BitVec2048::new()];
        for threshold in [0.0, 0.3, 0.7, 1.0] {
            for k in [0, 1, 2, 7, 20] {
                let result = scan_segments(
                    parts.iter().map(|p| Ok(p.as_slice())),
                    profile,
                    &queries,
                    opts(threshold, k),
                )
                .unwrap();
                assert_eq!(result.entries_scanned, 7);
                assert_eq!(result.segment_lengths, vec![2, 0, 3, 2]);
                for (q, got) in queries.iter().zip(result.queries) {
                    assert_eq!(
                        got.matching_count,
                        index.search_fp_threshold(q, threshold, 7).len()
                    );
                    assert_eq!(
                        got.hits,
                        index.search_fp_threshold(q, threshold, k),
                        "{profile:?} threshold={threshold} k={k}"
                    );
                }
            }
        }
    }
}
#[test]
fn rejects_invalid_limits_and_empty_inputs() {
    let data = snapshot(&molecules(), FpType::Ecfp4);
    let q = [BitVec2048::new()];
    let call = |o| scan_segments([Ok(data.as_slice())], FpType::Ecfp4, &q, o);
    for threshold in [f64::NAN, f64::INFINITY, -0.1, 1.1] {
        assert!(call(opts(threshold, 1)).is_err());
    }
    let mut o = opts(0.0, 2);
    o.max_results = 1;
    assert!(call(o).is_err());
    let mut o = opts(0.0, 2);
    o.max_total_results = 1;
    assert!(call(o).is_err());
    let mut o = opts(0.0, 1);
    o.max_entries = 6;
    assert!(call(o).is_err());
    let mut o = opts(0.0, 1);
    o.max_segments = 0;
    assert!(call(o).is_err());
    let mut o = opts(0.0, 1);
    o.max_queries = 0;
    assert!(call(o).is_err());
    assert!(scan_segments([Ok(data.as_slice())], FpType::Ecfp4, &[], opts(0.0, 1)).is_err());
    assert!(scan_segments::<&[u8], _>([], FpType::Ecfp4, &q, opts(0.0, 1)).is_err());
    let mut o = opts(0.0, 1);
    o.max_segments = 1;
    assert!(
        scan_segments(
            [Ok(data.as_slice()), Ok(data.as_slice())],
            FpType::Ecfp4,
            &q,
            o
        )
        .is_err()
    );
}
#[test]
fn later_bad_segment_invalidates_all_results_even_with_zero_k() {
    let good = snapshot(&molecules(), FpType::Ecfp4);
    let mut corrupt = good.clone();
    let n = corrupt.len();
    corrupt[n - 1] ^= 1;
    let q = [BitVec2048::new()];
    for k in [0, 2] {
        assert!(
            scan_segments(
                [Ok(good.as_slice()), Ok(corrupt.as_slice())],
                FpType::Ecfp4,
                &q,
                opts(0.0, k)
            )
            .is_err()
        );
        assert!(
            scan_segments(
                [Ok(good.as_slice()), Ok(&good[..good.len() - 1])],
                FpType::Ecfp4,
                &q,
                opts(0.0, k)
            )
            .is_err()
        );
        assert!(
            scan_segments(
                [Ok(good.as_slice()), Err(io::Error::other("read failure"))],
                FpType::Ecfp4,
                &q,
                opts(0.0, k)
            )
            .is_err()
        );
        assert!(scan_segments([Ok(good.as_slice())], FpType::Maccs, &q, opts(0.0, k)).is_err());
    }
}
#[test]
fn file_scan_matches_readers_and_reports_missing_files() {
    let mols = molecules();
    let parts = [
        snapshot(&mols[..3], FpType::Ecfp4),
        snapshot(&mols[3..], FpType::Ecfp4),
    ];
    let mut a = tempfile::NamedTempFile::new().unwrap();
    let mut b = tempfile::NamedTempFile::new().unwrap();
    a.write_all(&parts[0]).unwrap();
    b.write_all(&parts[1]).unwrap();
    let q = [chematic_fp::ecfp4(&mols[0])];
    let file = scan_segment_files(&[a.path(), b.path()], FpType::Ecfp4, &q, opts(0.0, 5)).unwrap();
    let reader = scan_segments(
        parts.iter().map(|x| Ok(Cursor::new(x))),
        FpType::Ecfp4,
        &q,
        opts(0.0, 5),
    )
    .unwrap();
    assert_eq!(file, reader);
    let mut one = opts(0.0, 5);
    one.max_segments = 1;
    let err = scan_segment_files(&[a.path(), b.path()], FpType::Ecfp4, &q, one).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    assert!(
        scan_segment_files(
            &[a.path(), std::path::Path::new("/this/path/does/not/exist")],
            FpType::Ecfp4,
            &q,
            opts(0.0, 5)
        )
        .is_err()
    );
}
