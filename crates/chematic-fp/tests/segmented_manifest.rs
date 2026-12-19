use chematic_fp::bitvec::BitVec2048;
use chematic_fp::disk_segmented::manifest::{
    SegmentManifest, build_segment_manifest, scan_manifest_files,
};
use chematic_fp::disk_segmented::{SegmentedScanOptions, scan_segment_files};
use chematic_fp::search::{FpType, PreparedFingerprintIndex};
use std::path::PathBuf;

fn fixture() -> (tempfile::TempDir, Vec<PathBuf>) {
    let dir = tempfile::tempdir().unwrap();
    let rows = [
        ["CCO", "C"].as_slice(),
        ["CCN"].as_slice(),
        ["c1ccccc1", "CCO"].as_slice(),
    ];
    let mut paths = Vec::new();
    for (i, part) in rows.iter().enumerate() {
        let mols: Vec<_> = part
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let index = PreparedFingerprintIndex::try_new(&mols, FpType::Ecfp4).unwrap();
        let path = dir.path().join(format!("{i}.idx"));
        let mut file = std::fs::File::create(&path).unwrap();
        if i == 1 {
            index.write_portable_snapshot(&mut file).unwrap();
        } else {
            index.write_snapshot(&mut file).unwrap();
        }
        paths.push(path);
    }
    (dir, paths)
}
fn opts(k: usize) -> SegmentedScanOptions {
    SegmentedScanOptions {
        threshold: 0.0,
        k,
        max_entries: 10,
        max_results: 10,
        max_segments: 4,
        max_queries: 4,
        max_total_results: 20,
    }
}

#[test]
fn manifest_roundtrips_and_matches_regular_scan() {
    let (_dir, paths) = fixture();
    let manifest = build_segment_manifest(&paths, FpType::Ecfp4, 4, 10).unwrap();
    assert_eq!(
        manifest
            .segments
            .iter()
            .map(|s| s.entries)
            .collect::<Vec<_>>(),
        [2, 1, 2]
    );
    let encoded = serde_json::to_vec(&manifest).unwrap();
    let decoded: SegmentManifest = serde_json::from_slice(&encoded).unwrap();
    assert_eq!(manifest, decoded);
    let queries = [
        chematic_fp::ecfp4(&chematic_smiles::parse("CCO").unwrap()),
        BitVec2048::new(),
    ];
    for k in [0, 1, 10] {
        let got = scan_manifest_files(&paths, &decoded, FpType::Ecfp4, &queries, opts(k)).unwrap();
        let expected = scan_segment_files(&paths, FpType::Ecfp4, &queries, opts(k)).unwrap();
        assert_eq!(got, expected);
    }
}

#[test]
fn manifest_rejects_reordered_replaced_corrupt_or_forged_segments() {
    let (_dir, paths) = fixture();
    let manifest = build_segment_manifest(&paths, FpType::Ecfp4, 4, 10).unwrap();
    let query = [BitVec2048::new()];
    for k in [0, 3] {
        let mut swapped = paths.clone();
        swapped.swap(0, 2);
        assert!(scan_manifest_files(&swapped, &manifest, FpType::Ecfp4, &query, opts(k)).is_err());
        let mut forged = manifest.clone();
        forged.segments[0].entries += 1;
        assert!(scan_manifest_files(&paths, &forged, FpType::Ecfp4, &query, opts(k)).is_err());
        let mut forged = manifest.clone();
        forged.segments[0].sha256[0] ^= 1;
        assert!(scan_manifest_files(&paths, &forged, FpType::Ecfp4, &query, opts(k)).is_err());
        let mut forged = manifest.clone();
        forged.segments[0].bytes += 1;
        assert!(scan_manifest_files(&paths, &forged, FpType::Ecfp4, &query, opts(k)).is_err());
        assert!(scan_manifest_files(&paths, &manifest, FpType::Maccs, &query, opts(k)).is_err());
    }
    std::fs::copy(&paths[2], &paths[0]).unwrap();
    assert!(scan_manifest_files(&paths, &manifest, FpType::Ecfp4, &query, opts(0)).is_err());
    let mut corrupt = std::fs::read(&paths[1]).unwrap();
    *corrupt.last_mut().unwrap() ^= 1;
    std::fs::write(&paths[1], corrupt).unwrap();
    assert!(build_segment_manifest(&paths, FpType::Ecfp4, 4, 10).is_err());
    assert!(build_segment_manifest(&paths, FpType::Ecfp4, 2, 10).is_err());
}

#[test]
fn corruption_reports_the_failing_segment_in_full_and_selected_scans() {
    use chematic_fp::disk_segmented::manifest::scan_manifest_selection;
    let (_dir, paths) = fixture();
    let manifest = build_segment_manifest(&paths, FpType::Ecfp4, 4, 10).unwrap();
    let mut bytes = std::fs::read(&paths[2]).unwrap();
    *bytes.last_mut().unwrap() ^= 1;
    std::fs::write(&paths[2], bytes).unwrap();
    let query = [BitVec2048::new()];
    let err = scan_manifest_files(&paths, &manifest, FpType::Ecfp4, &query, opts(0)).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("segment 2"), "{err}");
    let err = scan_manifest_selection(&paths, &manifest, &[2], FpType::Ecfp4, &query, opts(0))
        .unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("selected segment 2"), "{err}");
    let err = build_segment_manifest(&paths, FpType::Ecfp4, 4, 10).unwrap_err();
    assert!(err.to_string().contains("segment 2"), "{err}");
}

#[test]
fn range_writer_partitions_index_into_independent_verified_segments() {
    let molecules: Vec<_> = ["C", "CCO", "CCN", "c1ccccc1", "O"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let index = PreparedFingerprintIndex::try_new(&molecules, FpType::Ecfp4).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let ranges = [0..2, 2..2, 2..4, 4..5];
    let mut paths = Vec::new();
    for (i, range) in ranges.into_iter().enumerate() {
        let path = dir.path().join(format!("range-{i}"));
        index
            .write_portable_snapshot_range(range, std::fs::File::create(&path).unwrap())
            .unwrap();
        paths.push(path);
    }
    let manifest = build_segment_manifest(&paths, FpType::Ecfp4, 4, 5).unwrap();
    let query = chematic_fp::ecfp4(&molecules[0]);
    let result = scan_manifest_files(
        &paths,
        &manifest,
        FpType::Ecfp4,
        std::slice::from_ref(&query),
        opts(10),
    )
    .unwrap();
    assert_eq!(result.segment_lengths, [2, 0, 2, 1]);
    assert_eq!(
        result.queries[0].hits,
        index.search_fp_threshold(&query, 0.0, 10)
    );
    for (start, end) in [(6, 7), (4, 3), (0, 6)] {
        let range = start..end;
        let mut bytes = Vec::new();
        assert!(
            index
                .write_portable_snapshot_range(range, &mut bytes)
                .is_err()
        );
        assert!(bytes.is_empty());
    }
}

#[test]
fn selected_segments_preserve_global_ids_without_opening_others() {
    use chematic_fp::disk_segmented::manifest::scan_manifest_selection;
    let (_dir, paths) = fixture();
    let manifest = build_segment_manifest(&paths, FpType::Ecfp4, 4, 10).unwrap();
    let queries = [
        chematic_fp::ecfp4(&chematic_smiles::parse("CCO").unwrap()),
        BitVec2048::new(),
    ];
    let all = scan_manifest_files(&paths, &manifest, FpType::Ecfp4, &queries, opts(10)).unwrap();
    let partial = scan_manifest_selection(
        &paths,
        &manifest,
        &[0, 2],
        FpType::Ecfp4,
        &queries,
        opts(10),
    )
    .unwrap();
    assert_eq!(partial.selected_segments, [0, 2]);
    assert_eq!(partial.entries_verified, 4);
    assert_eq!(partial.declared_total_entries, 5);
    for (got, full) in partial.queries.iter().zip(&all.queries) {
        let expected: Vec<_> = full
            .hits
            .iter()
            .copied()
            .filter(|(id, _)| *id != 2)
            .collect();
        assert_eq!(got.hits, expected);
        assert_eq!(got.matching_count, expected.len());
    }
    let top = scan_manifest_selection(&paths, &manifest, &[0, 2], FpType::Ecfp4, &queries, opts(1))
        .unwrap();
    for (top, full) in top.queries.iter().zip(&partial.queries) {
        assert_eq!(top.hits, full.hits[..1]);
        assert_eq!(top.matching_count, full.matching_count);
    }
    std::fs::remove_file(&paths[1]).unwrap();
    assert!(
        scan_manifest_selection(&paths, &manifest, &[0, 2], FpType::Ecfp4, &queries, opts(0))
            .is_ok()
    );
    assert!(scan_manifest_files(&paths, &manifest, FpType::Ecfp4, &queries, opts(0)).is_err());
    let mut corrupt = std::fs::read(&paths[2]).unwrap();
    *corrupt.last_mut().unwrap() ^= 1;
    std::fs::write(&paths[2], corrupt).unwrap();
    assert!(
        scan_manifest_selection(&paths, &manifest, &[0, 2], FpType::Ecfp4, &queries, opts(0))
            .is_err()
    );
}

#[test]
fn selected_segment_search_rejects_invalid_selection_and_manifest_limits() {
    use chematic_fp::disk_segmented::manifest::scan_manifest_selection;
    let (_dir, paths) = fixture();
    let manifest = build_segment_manifest(&paths, FpType::Ecfp4, 4, 10).unwrap();
    let queries = [BitVec2048::new()];
    for selection in [&[][..], &[0, 0], &[2, 1], &[3]] {
        assert!(
            scan_manifest_selection(
                &paths,
                &manifest,
                selection,
                FpType::Ecfp4,
                &queries,
                opts(1)
            )
            .is_err()
        );
    }
    let mut o = opts(1);
    o.max_entries = 4;
    assert!(scan_manifest_selection(&paths, &manifest, &[0], FpType::Ecfp4, &queries, o).is_err());
    let mut wrong = manifest.clone();
    wrong.segments[2].entries = u64::MAX;
    assert!(
        scan_manifest_selection(&paths, &wrong, &[0], FpType::Ecfp4, &queries, opts(1)).is_err()
    );
    let mut wrong = manifest.clone();
    wrong.segments[0].entries = 1;
    assert!(
        scan_manifest_selection(&paths, &wrong, &[0], FpType::Ecfp4, &queries, opts(1)).is_err()
    );
}

#[test]
fn manifest_keeps_each_profile_and_reports_missing_selected_files() {
    use chematic_fp::disk_segmented::manifest::scan_manifest_selection;
    let dir = tempfile::tempdir().unwrap();
    let mol = chematic_smiles::parse("CCO").unwrap();
    for (profile, expected) in [
        (FpType::Ecfp4, "ecfp4"),
        (FpType::Ecfp6, "ecfp6"),
        (FpType::Ecfp4Chiral, "ecfp4_chiral"),
        (FpType::Fcfp4, "fcfp4"),
        (FpType::Maccs, "maccs"),
        (FpType::TopoPath, "topo_path"),
        (FpType::RdkitEcfp4, "rdkit_ecfp4"),
    ] {
        let path = dir.path().join(format!("{expected}.idx"));
        let index = PreparedFingerprintIndex::try_new(std::slice::from_ref(&mol), profile).unwrap();
        index
            .write_portable_snapshot(std::fs::File::create(&path).unwrap())
            .unwrap();
        let paths = [path];
        let manifest = build_segment_manifest(&paths, profile, 1, 1).unwrap();
        assert_eq!(manifest.profile, expected);
        let query = [BitVec2048::new()];
        assert!(scan_manifest_selection(&paths, &manifest, &[0], profile, &query, opts(1)).is_ok());
        std::fs::remove_file(&paths[0]).unwrap();
        let error =
            scan_manifest_selection(&paths, &manifest, &[0], profile, &query, opts(1)).unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::NotFound);
        assert!(error.to_string().contains("segment 0"));
        assert!(build_segment_manifest(&paths, profile, 1, 1).is_err());
    }
}
