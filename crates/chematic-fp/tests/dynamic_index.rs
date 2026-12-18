use chematic_fp::search::{DynamicFingerprintIndex, FpType, PreparedFingerprintIndex};

#[test]
fn deletes_and_compacts_without_changing_stable_ids_or_search_order() {
    let molecules: Vec<_> = ["CCO", "C", "CCO", "CCN", "c1ccccc1", "CCO"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let mut dynamic = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for (i, mol) in molecules.iter().enumerate() {
        assert_eq!(dynamic.try_push(mol).unwrap(), i);
    }
    assert!(dynamic.remove(0));
    assert!(dynamic.remove(2));
    assert!(!dynamic.remove(2));
    assert!(!dynamic.remove(100));
    let remaining = [1usize, 3, 4, 5];
    let baseline = PreparedFingerprintIndex::try_new(
        &remaining
            .iter()
            .map(|&i| molecules[i].clone())
            .collect::<Vec<_>>(),
        FpType::Ecfp4,
    )
    .unwrap();
    let queries = [
        chematic_fp::ecfp4(&molecules[0]),
        chematic_fp::bitvec::BitVec2048::new(),
    ];
    for q in &queries {
        for threshold in [0.0, 0.3, 0.7, 1.0] {
            for k in [0, 1, 2, 10] {
                let expected: Vec<_> = baseline
                    .search_fp_threshold(q, threshold, k)
                    .into_iter()
                    .map(|(i, s)| (remaining[i], s))
                    .collect();
                assert_eq!(dynamic.search_fp_threshold(q, threshold, k), expected);
            }
        }
    }
    assert_eq!(dynamic.len(), 4);
    assert_eq!(dynamic.allocated_len(), 6);
    assert_eq!(dynamic.compact(), 2);
    assert_eq!(dynamic.compact(), 0);
    assert_eq!(dynamic.allocated_len(), 4);
    assert_eq!(dynamic.try_push(&molecules[0]).unwrap(), 6);
    assert_eq!(
        dynamic
            .search_fp_threshold(&queries[0], 1.0, 10)
            .iter()
            .map(|x| x.0)
            .collect::<Vec<_>>(),
        vec![5, 6]
    );
    assert!(!dynamic.remove(0));
}

#[test]
fn compaction_rebuilds_population_buckets_at_the_boundary() {
    let mol = chematic_smiles::parse("CCO").unwrap();
    let q = chematic_fp::ecfp4(&mol);
    let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..4100 {
        index.try_push(&mol).unwrap();
    }
    for id in 0..6 {
        assert!(index.remove(id));
    }
    assert_eq!(index.compact(), 6);
    assert_eq!(index.len(), 4094);
    assert_eq!(
        index
            .search_fp_threshold(&q, 1.0, 3)
            .iter()
            .map(|x| x.0)
            .collect::<Vec<_>>(),
        [6, 7, 8]
    );
    assert_eq!(index.try_push(&mol).unwrap(), 4100);
    assert_eq!(index.try_push(&mol).unwrap(), 4101);
    assert_eq!(
        index
            .search_fp_threshold(&q, 1.0, 3)
            .iter()
            .map(|x| x.0)
            .collect::<Vec<_>>(),
        [6, 7, 8]
    );
}

#[test]
fn diagnostic_counts_reflect_tombstones_and_selective_buckets() {
    use chematic_fp::bitvec::BitVec2048;
    let mol = chematic_smiles::parse("CCO").unwrap();
    let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..4096 {
        index.try_push(&mol).unwrap();
    }
    assert!(index.remove(5));
    let (hits, stats) = index.search_fp_threshold_with_stats(&BitVec2048::new(), 1.0, 3);
    assert!(hits.is_empty());
    assert!(stats.used_population_buckets);
    assert_eq!(stats.slots_examined, 0);
    assert_eq!(stats.exact_comparisons, 0);

    let query = chematic_fp::ecfp4(&mol);
    let (hits, stats) = index.search_fp_threshold_with_stats(&query, 0.0, 3);
    assert_eq!(hits, index.search_fp_threshold(&query, 0.0, 3));
    assert!(!stats.used_population_buckets);
    assert_eq!(stats.slots_examined, 4096);
    assert_eq!(stats.population_candidates, 4095);
    assert_eq!(stats.exact_comparisons, 4095);
    assert_eq!(stats.matching_candidates, 4095);
    let (hits, stats) = index.search_fp_threshold_with_stats(&query, f64::NAN, 3);
    assert!(hits.is_empty());
    assert_eq!(stats, Default::default());
}

#[test]
fn selective_bucket_search_keeps_stable_ids_after_deletion_and_compaction() {
    let common = chematic_smiles::parse("CCO").unwrap();
    let rare = chematic_smiles::parse("C").unwrap();
    let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..4096 {
        index.try_push(&common).unwrap();
    }
    let deleted = index.try_push(&rare).unwrap();
    let retained = index.try_push(&rare).unwrap();
    assert!(index.remove(deleted));
    let q = chematic_fp::ecfp4(&rare);
    let (hits, stats) = index.search_fp_threshold_with_stats(&q, 1.0, 10);
    assert!(stats.used_population_buckets);
    assert_eq!(stats.slots_examined, 2);
    assert_eq!(stats.exact_comparisons, 1);
    assert_eq!(hits, [(retained, 1.0)]);
    assert_eq!(index.compact(), 1);
    let (compacted, stats) = index.search_fp_threshold_with_stats(&q, 1.0, 10);
    assert!(stats.used_population_buckets);
    assert_eq!(stats.slots_examined, 1);
    assert_eq!(compacted, hits);
}

#[test]
fn snapshots_preserve_tombstones_ids_and_search_across_restart() {
    let molecules: Vec<_> = ["CCO", "C", "CCN", "CCO"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let mut index = DynamicFingerprintIndex::new(FpType::RdkitEcfp4);
    for mol in &molecules {
        index.try_push(mol).unwrap();
    }
    assert!(index.remove(0));
    assert!(index.remove(2));
    let query = chematic_fp::ecfp4(&molecules[0]);
    let expected: Vec<_> = [0.0, 0.7, 1.0]
        .map(|t| index.search_fp_threshold(&query, t, 10))
        .into();
    let mut bytes = Vec::new();
    index.write_snapshot(&mut bytes).unwrap();
    let mut restored = DynamicFingerprintIndex::read_snapshot(bytes.as_slice(), 4).unwrap();
    assert_eq!(restored.len(), 2);
    assert_eq!(restored.allocated_len(), 4);
    for (t, hits) in [0.0, 0.7, 1.0].into_iter().zip(&expected) {
        assert_eq!(&restored.search_fp_threshold(&query, t, 10), hits);
    }
    assert!(!restored.remove(0));
    assert_eq!(restored.try_push(&molecules[0]).unwrap(), 4);
    assert_eq!(restored.compact(), 2);
    let mut compacted = Vec::new();
    restored.write_snapshot(&mut compacted).unwrap();
    let mut again = DynamicFingerprintIndex::read_snapshot(compacted.as_slice(), 3).unwrap();
    assert_eq!(
        again.search_fp_threshold(&query, 0.7, 10),
        restored.search_fp_threshold(&query, 0.7, 10)
    );
    assert_eq!(again.try_push(&molecules[0]).unwrap(), 5);
    let file = tempfile::NamedTempFile::new().unwrap();
    again.save_snapshot_atomic(file.path()).unwrap();
    let file_data = std::fs::read(file.path()).unwrap();
    assert_eq!(
        DynamicFingerprintIndex::read_snapshot(file_data.as_slice(), 4)
            .unwrap()
            .len(),
        4
    );
}

#[test]
fn snapshots_reject_truncation_corruption_invalid_mapping_and_limits() {
    use sha2::{Digest, Sha256};
    let mol = chematic_smiles::parse("CCO").unwrap();
    let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
    index.try_push(&mol).unwrap();
    index.try_push(&mol).unwrap();
    let mut data = Vec::new();
    index.write_snapshot(&mut data).unwrap();
    for end in 0..data.len() {
        assert!(DynamicFingerprintIndex::read_snapshot(&data[..end], 2).is_err());
    }
    assert!(DynamicFingerprintIndex::read_snapshot(data.as_slice(), 1).is_err());
    let mut extra = data.clone();
    extra.push(0);
    assert!(DynamicFingerprintIndex::read_snapshot(extra.as_slice(), 2).is_err());
    let mut corrupted = data.clone();
    let end = corrupted.len() - 1;
    corrupted[end] ^= 1;
    assert!(DynamicFingerprintIndex::read_snapshot(corrupted.as_slice(), 2).is_err());
    // Duplicate IDs, invalid live flag, and next_id below an existing ID must
    // be rejected even when the outer checksum is internally consistent.
    for (offset, value) in [(33usize, 0u8), (32, 2), (8, 0)] {
        let mut bad = data.clone();
        bad[offset] = value;
        let end = bad.len() - 32;
        let hash = Sha256::digest(&bad[..end]);
        bad[end..].copy_from_slice(&hash);
        assert!(
            DynamicFingerprintIndex::read_snapshot(bad.as_slice(), 2).is_err(),
            "offset {offset}"
        );
    }
}
