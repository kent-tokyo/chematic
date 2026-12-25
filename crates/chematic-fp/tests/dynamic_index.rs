use chematic_fp::search::{DynamicFingerprintIndex, FpType, PreparedFingerprintIndex};

#[test]
fn memory_diagnostics_report_retained_capacity_and_bucket_rebuild() {
    let mol = chematic_smiles::parse("CCO").unwrap();
    let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
    assert_eq!(index.memory_stats().total_bytes(), 0);
    for _ in 0..4096 {
        index.try_push(&mol).unwrap();
    }
    let before = index.memory_stats();
    assert!(before.fingerprint_bytes >= 4096 * 256);
    assert!(before.stable_id_bytes >= 4096 * std::mem::size_of::<usize>());
    assert!(before.live_flags_bytes >= 4096);
    assert!(before.population_bucket_bytes > 0);
    for id in 0..3 {
        assert!(index.remove(id));
    }
    assert_eq!(index.memory_stats(), before);
    assert_eq!(index.compact(), 3);
    let after = index.memory_stats();
    assert_eq!(after.population_bucket_bytes, 0);
    assert!(after.total_bytes() < before.total_bytes());
}

#[test]
fn compaction_releases_deleted_fingerprint_capacity() {
    let mol = chematic_smiles::parse("CCO").unwrap();
    let query = chematic_fp::ecfp4(&mol);
    let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..1024 {
        index.try_push(&mol).unwrap();
    }
    let before = index.memory_stats();
    for id in 0..1020 {
        assert!(index.remove(id));
    }
    assert_eq!(index.compact(), 1020);
    let after = index.memory_stats();
    assert!(after.fingerprint_bytes < before.fingerprint_bytes);
    assert!(after.total_bytes() < before.total_bytes());
    assert_eq!(
        index
            .search_fp_threshold(&query, 1.0, 10)
            .iter()
            .map(|x| x.0)
            .collect::<Vec<_>>(),
        [1020, 1021, 1022, 1023]
    );
    assert_eq!(index.try_push(&mol).unwrap(), 1024);
}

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

#[cfg(feature = "snapshot")]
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

#[cfg(feature = "snapshot")]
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

#[cfg(feature = "snapshot")]
#[test]
fn delta_replays_appends_deletions_and_compaction_without_reusing_ids() {
    let molecules: Vec<_> = ["CCO", "C", "CCN", "c1ccccc1"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for mol in &molecules {
        base.try_push(mol).unwrap();
    }
    assert!(base.remove(1));
    let mut target = base.clone();
    assert!(target.remove(0));
    assert_eq!(target.compact(), 2);
    assert_eq!(target.try_push(&molecules[0]).unwrap(), 4);
    assert_eq!(target.try_push(&molecules[1]).unwrap(), 5);
    assert!(target.remove(5));
    assert_eq!(target.compact(), 1);
    assert_eq!(target.try_push(&molecules[2]).unwrap(), 6);
    let mut delta = Vec::new();
    base.write_delta(&target, &mut delta).unwrap();
    let mut replay = base.clone();
    replay.apply_delta(delta.as_slice(), 5, 4).unwrap();
    assert_eq!(replay.len(), target.len());
    for mol in &molecules {
        let query = chematic_fp::ecfp4(mol);
        for threshold in [0.0, 0.3, 0.7, 1.0] {
            assert_eq!(
                replay.search_fp_threshold(&query, threshold, 10),
                target.search_fp_threshold(&query, threshold, 10)
            );
        }
    }
    let mut next_target = target.clone();
    assert_eq!(next_target.try_push(&molecules[0]).unwrap(), 7);
    let mut next_delta = Vec::new();
    target.write_delta(&next_target, &mut next_delta).unwrap();
    replay.apply_delta(next_delta.as_slice(), 1, 5).unwrap();
    assert_eq!(replay.try_push(&molecules[0]).unwrap(), 8);
}

#[cfg(feature = "snapshot")]
#[test]
fn unpruned_delta_preserves_buckets_and_ids_at_population_boundary() {
    use chematic_fp::bitvec::BitVec2048;
    let molecule = chematic_smiles::parse("CCO").unwrap();
    let other = chematic_smiles::parse("C").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..4095 {
        base.try_push(&molecule).unwrap();
    }
    for batch in 0..2 {
        let mut target = base.clone();
        assert!(target.remove(batch));
        assert_eq!(target.try_push(&other).unwrap(), 4095 + batch);
        let mut delta = Vec::new();
        base.write_delta(&target, &mut delta).unwrap();
        base.apply_delta(delta.as_slice(), 2, 4097).unwrap();
        let mut a = Vec::new();
        let mut b = Vec::new();
        base.write_snapshot(&mut a).unwrap();
        target.write_snapshot(&mut b).unwrap();
        assert_eq!(a, b);
        let (hits, stats) = base.search_fp_threshold_with_stats(&BitVec2048::new(), 1.0, 5);
        assert!(hits.is_empty());
        assert!(stats.used_population_buckets);
        assert_eq!(stats.slots_examined, 0);
        let query = chematic_fp::ecfp4(&other);
        assert_eq!(
            base.search_fp_threshold(&query, 0.0, 10),
            target.search_fp_threshold(&query, 0.0, 10)
        );
    }
}

#[cfg(feature = "snapshot")]
#[test]
fn unpruned_delta_with_late_invalid_addition_does_not_delete_or_append() {
    use sha2::{Digest, Sha256};
    let molecule = chematic_smiles::parse("CCO").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    base.try_push(&molecule).unwrap();
    let mut target = base.clone();
    assert!(target.remove(0));
    target.try_push(&molecule).unwrap();
    target.try_push(&molecule).unwrap();
    let mut delta = Vec::new();
    base.write_delta(&target, &mut delta).unwrap();
    // The final addition has an invalid live flag, after a valid deletion and addition.
    let flag = 72 + 8 + 265 + 8;
    delta[flag] = 2;
    let end = delta.len() - 32;
    let digest = Sha256::digest(&delta[..end]);
    delta[end..].copy_from_slice(&digest);
    let mut before = Vec::new();
    base.write_snapshot(&mut before).unwrap();
    assert!(base.apply_delta(delta.as_slice(), 3, 3).is_err());
    let mut after = Vec::new();
    base.write_snapshot(&mut after).unwrap();
    assert_eq!(before, after);
    assert_eq!(base.try_push(&molecule).unwrap(), 1);
}

#[cfg(feature = "snapshot")]
#[test]
fn pruned_delta_rebuilds_population_buckets_on_both_sides_of_threshold() {
    use chematic_fp::bitvec::BitVec2048;
    let molecule = chematic_smiles::parse("CCO").unwrap();
    let other = chematic_smiles::parse("C").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..4100 {
        base.try_push(&molecule).unwrap();
    }
    for id in [0, 2, 10] {
        assert!(base.remove(id));
    }
    for batch in 0..2 {
        let mut target = base.clone();
        if batch == 0 {
            assert!(target.remove(1));
        } else {
            for id in [3, 4, 5, 6, 7] {
                assert!(target.remove(id));
            }
        }
        let pruned = target.compact();
        if batch == 0 {
            for _ in 0..3 {
                target.try_push(&other).unwrap();
            }
        }
        let mut delta = Vec::new();
        base.write_delta(&target, &mut delta).unwrap();
        base.apply_delta(delta.as_slice(), pruned * 2 + 4, 4103)
            .unwrap();
        let mut actual = Vec::new();
        let mut expected = Vec::new();
        base.write_snapshot(&mut actual).unwrap();
        target.write_snapshot(&mut expected).unwrap();
        assert_eq!(actual, expected);
        let (_, stats) = base.search_fp_threshold_with_stats(&BitVec2048::new(), 1.0, 3);
        assert_eq!(stats.used_population_buckets, base.allocated_len() >= 4096);
        let query = chematic_fp::ecfp4(&other);
        for threshold in [0.0, 0.7, 1.0] {
            assert_eq!(
                base.search_fp_threshold(&query, threshold, 10),
                target.search_fp_threshold(&query, threshold, 10)
            );
        }
    }
}

#[cfg(feature = "snapshot")]
#[test]
fn pruned_delta_rejects_pruning_live_row_without_state_changes() {
    use sha2::{Digest, Sha256};
    let molecule = chematic_smiles::parse("CCO").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..3 {
        base.try_push(&molecule).unwrap();
    }
    assert!(base.remove(0));
    let mut target = base.clone();
    target.compact();
    let mut delta = Vec::new();
    base.write_delta(&target, &mut delta).unwrap();
    // Replace the pruned tombstone ID with an existing live ID and rehash.
    delta[72] = 1;
    let end = delta.len() - 32;
    let digest = Sha256::digest(&delta[..end]);
    delta[end..].copy_from_slice(&digest);
    let mut before = Vec::new();
    base.write_snapshot(&mut before).unwrap();
    assert!(base.apply_delta(delta.as_slice(), 1, 3).is_err());
    let mut after = Vec::new();
    base.write_snapshot(&mut after).unwrap();
    assert_eq!(before, after);
}

#[cfg(feature = "snapshot")]
#[test]
fn dynamic_delta_sequences_match_full_snapshots() {
    let molecules: Vec<_> = ["C", "CCO", "CCN", "c1ccccc1"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    let mut next_id = 0usize;
    let mut state = 0x6274_57ab_u64;
    for cycle in 0..80 {
        let mut target = base.clone();
        for _ in 0..6 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            if state & 1 == 0 && next_id > 0 {
                target.remove((state as usize >> 8) % next_id);
            } else {
                assert_eq!(
                    target
                        .try_push(&molecules[(state as usize >> 8) % molecules.len()])
                        .unwrap(),
                    next_id
                );
                next_id += 1;
            }
        }
        if cycle % 3 == 0 {
            target.compact();
        }
        let mut delta = Vec::new();
        base.write_delta(&target, &mut delta).unwrap();
        base.apply_delta(delta.as_slice(), 20, next_id).unwrap();
        let mut actual = Vec::new();
        let mut expected = Vec::new();
        base.write_snapshot(&mut actual).unwrap();
        target.write_snapshot(&mut expected).unwrap();
        assert_eq!(actual, expected, "cycle {cycle}");
        let query = chematic_fp::ecfp4(&molecules[cycle % molecules.len()]);
        assert_eq!(
            base.search_fp_threshold(&query, 0.7, 10),
            target.search_fp_threshold(&query, 0.7, 10)
        );
    }
}

#[cfg(feature = "snapshot")]
#[test]
fn delta_rejects_wrong_base_corruption_truncation_and_limits_without_mutation() {
    let m = chematic_smiles::parse("CCO").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    base.try_push(&m).unwrap();
    let mut target = base.clone();
    target.try_push(&m).unwrap();
    let mut delta = Vec::new();
    base.write_delta(&target, &mut delta).unwrap();
    let query = chematic_fp::ecfp4(&m);
    let expected = base.search_fp_threshold(&query, 0.0, 10);
    for end in 0..delta.len() {
        let mut index = base.clone();
        assert!(index.apply_delta(&delta[..end], 3, 3).is_err());
        assert_eq!(index.search_fp_threshold(&query, 0.0, 10), expected);
    }
    let mut corrupt = delta.clone();
    corrupt[50] ^= 1;
    let mut index = base.clone();
    assert!(index.apply_delta(corrupt.as_slice(), 3, 3).is_err());
    assert!(index.apply_delta(delta.as_slice(), 0, 3).is_err());
    assert!(index.apply_delta(delta.as_slice(), 3, 1).is_err());
    let mut different_base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    different_base
        .try_push(&chematic_smiles::parse("CCN").unwrap())
        .unwrap();
    assert!(different_base.apply_delta(delta.as_slice(), 3, 3).is_err());
    assert_eq!(index.search_fp_threshold(&query, 0.0, 10), expected);
    let mut extra = delta.clone();
    extra.push(0);
    assert!(index.apply_delta(extra.as_slice(), 3, 3).is_err());
}

#[cfg(feature = "snapshot")]
#[test]
fn delta_rejects_semantically_invalid_but_checksummed_operations() {
    use sha2::{Digest, Sha256};
    let m = chematic_smiles::parse("CCO").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    base.try_push(&m).unwrap();
    let mut target = base.clone();
    assert!(target.remove(0));
    target.try_push(&m).unwrap();
    let mut bytes = Vec::new();
    base.write_delta(&target, &mut bytes).unwrap();
    // Header 72 bytes, one deleted ID, then one new ID and its live flag.
    for (offset, value) in [(72usize, 1u8), (80, 0), (88, 2), (40, 0)] {
        let mut malformed = bytes.clone();
        malformed[offset] = value;
        let end = malformed.len() - 32;
        let digest = Sha256::digest(&malformed[..end]);
        malformed[end..].copy_from_slice(&digest);
        let mut restored = base.clone();
        assert!(
            restored.apply_delta(malformed.as_slice(), 2, 2).is_err(),
            "{offset}"
        );
        assert_eq!(restored.len(), 1);
        assert_eq!(restored.try_push(&m).unwrap(), 1);
    }
}

#[cfg(feature = "snapshot")]
#[test]
fn delta_file_replays_after_restart_and_matches_target_snapshot() {
    let molecule = chematic_smiles::parse("CCO").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    for _ in 0..256 {
        base.try_push(&molecule).unwrap();
    }
    let directory = tempfile::tempdir().unwrap();
    let base_path = directory.path().join("base.idx");
    base.save_snapshot_atomic(&base_path).unwrap();
    let mut target = base.clone();
    target.try_push(&molecule).unwrap();
    assert!(target.remove(2));
    let delta_path = directory.path().join("update.delta");
    let mut file = std::fs::File::create(&delta_path).unwrap();
    base.write_delta(&target, &mut file).unwrap();
    drop(file);
    assert!(
        std::fs::metadata(&delta_path).unwrap().len()
            < std::fs::metadata(&base_path).unwrap().len()
    );
    let mut restarted =
        DynamicFingerprintIndex::read_snapshot(std::fs::File::open(base_path).unwrap(), 256)
            .unwrap();
    restarted
        .apply_delta(std::fs::File::open(delta_path).unwrap(), 2, 257)
        .unwrap();
    let mut actual = Vec::new();
    let mut expected = Vec::new();
    restarted.write_snapshot(&mut actual).unwrap();
    target.write_snapshot(&mut expected).unwrap();
    assert_eq!(actual, expected);
}

#[cfg(feature = "snapshot")]
#[test]
fn atomic_delta_save_preserves_destination_on_error_and_replays() {
    let mol = chematic_smiles::parse("CCO").unwrap();
    let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
    base.try_push(&mol).unwrap();
    let mut target = base.clone();
    target.try_push(&mol).unwrap();
    let incompatible = DynamicFingerprintIndex::new(FpType::Ecfp6);
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("update.delta");
    std::fs::write(&path, b"previous").unwrap();
    assert!(base.save_delta_atomic(&incompatible, &path).is_err());
    assert_eq!(std::fs::read(&path).unwrap(), b"previous");
    base.save_delta_atomic(&target, &path).unwrap();
    let mut restarted = base.clone();
    restarted
        .apply_delta(std::fs::File::open(&path).unwrap(), 1, 2)
        .unwrap();
    let mut actual = Vec::new();
    let mut expected = Vec::new();
    restarted.write_snapshot(&mut actual).unwrap();
    target.write_snapshot(&mut expected).unwrap();
    assert_eq!(actual, expected);
}
