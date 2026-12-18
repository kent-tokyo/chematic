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
    for range in [6..7, 4..3, 0..6] {
        let mut bytes = Vec::new();
        assert!(
            index
                .write_portable_snapshot_range(range, &mut bytes)
                .is_err()
        );
        assert!(bytes.is_empty());
    }
}
