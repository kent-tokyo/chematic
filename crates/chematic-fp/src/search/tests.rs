use super::*;
use chematic_smiles::parse;

fn benzene() -> Molecule {
    parse("c1ccccc1").unwrap()
}
fn toluene() -> Molecule {
    parse("Cc1ccccc1").unwrap()
}
fn naphthalene() -> Molecule {
    parse("c1ccc2ccccc2c1").unwrap()
}
fn ethane() -> Molecule {
    parse("CC").unwrap()
}

#[cfg(feature = "snapshot")]
#[test]
fn restored_indexes_rebuild_population_screen_and_preserve_search() {
    for n in [4095usize, 4096, 5000] {
        let fingerprints: Vec<_> = (0..n)
            .map(|i| {
                let mut fp = BitVec2048::new();
                for bit in 0..i % 35 {
                    fp.set((bit * 17 + i % 9) % 2048);
                }
                fp
            })
            .collect();
        let popcounts: Vec<_> = fingerprints.iter().map(BitVec2048::popcount).collect();
        let original = PreparedFingerprintIndex {
            fp_type: FpType::Ecfp4,
            popcount_buckets: build_popcount_buckets(&popcounts),
            fingerprints,
            popcounts,
        };
        let mut bytes = Vec::new();
        original.write_snapshot(&mut bytes).unwrap();
        let restored = PreparedFingerprintIndex::read_snapshot(bytes.as_slice(), n).unwrap();
        let from_sorted = original.clone().into_population_sorted().into_prepared();
        for index in [&restored, &from_sorted] {
            assert_eq!(index.popcount_buckets.is_some(), n >= 4096);
            for threshold in [0.0, 0.5, 0.7, 0.9, 1.0] {
                let query = &original.fingerprints[n / 2];
                assert_eq!(
                    index.search_fp_threshold(query, threshold, n),
                    original.search_fp_threshold(query, threshold, n)
                );
                assert_eq!(
                    index.population_screen_count(query, threshold),
                    original.population_screen_count(query, threshold)
                );
            }
        }
    }
}

#[test]
fn truncation_keeps_ids_and_rebuilds_screen_after_later_appends() {
    let mol = ethane();
    let mut index = PreparedFingerprintIndex::new(&vec![mol.clone(); 4097], FpType::Ecfp4);
    index.truncate(4096);
    assert!(index.popcount_buckets.is_some());
    let expected = index.search(&mol, 4096);
    index.truncate(4095);
    assert!(index.popcount_buckets.is_none());
    index.try_push(&mol).unwrap();
    assert!(index.popcount_buckets.is_some());
    assert_eq!(index.search(&mol, 4096), expected);
    index.truncate(usize::MAX);
    assert_eq!(index.len(), 4096);
    index.clear();
    assert!(index.is_empty());
    assert_eq!(index.fp_type(), FpType::Ecfp4);
    index.try_push(&mol).unwrap();
    assert_eq!(index.search(&mol, 5)[0].0, 0);
}

#[test]
fn prepared_screen_count_handles_empty_invalid_and_molecular_queries() {
    let mol = ethane();
    let mut index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
    assert_eq!(
        index.try_population_screen_count(&mol, 0.0).unwrap(),
        Some(0)
    );
    assert_eq!(
        index.try_population_screen_count(&mol, f64::NAN).unwrap(),
        None
    );
    index.try_push(&mol).unwrap();
    assert_eq!(
        index.try_population_screen_count(&mol, 1.0).unwrap(),
        Some(1)
    );
    assert_eq!(index.try_population_screen_count(&mol, 1.1).unwrap(), None);
}

#[test]
fn ordered_remove_updates_ids_and_population_screen() {
    let a = parse("CC").unwrap();
    let b = parse("CCO").unwrap();
    let c = parse("c1ccccc1").unwrap();
    let mut db = vec![a.clone(); 4098];
    db[17] = b;
    db[4097] = c.clone();
    let mut index = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
    assert!(!index.remove(4098));
    assert!(index.remove(17));
    db.remove(17);
    let expected = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
    assert_eq!(
        index.search_threshold(&c, 0.7, db.len()),
        expected.search_threshold(&c, 0.7, db.len())
    );
    assert_eq!(
        index.try_population_screen_count(&c, 0.7).unwrap(),
        expected.try_population_screen_count(&c, 0.7).unwrap()
    );
    assert!(index.remove(0));
    assert!(index.remove(0));
    assert_eq!(index.len(), 4095);
    assert!(index.popcount_buckets.is_none());
}

#[test]
fn population_sorted_index_preserves_results_and_tie_order() {
    for n in [0usize, 1, 37, 5000] {
        let mut fps = Vec::new();
        for i in 0..n {
            let mut fp = BitVec2048::new();
            for bit in 0..(i % 35) {
                fp.set((bit * 17 + i % 9) % 2048);
            }
            fps.push(fp);
        }
        let popcounts: Vec<_> = fps.iter().map(BitVec2048::popcount).collect();
        for with_buckets in [false, true] {
            let buckets = with_buckets.then(|| {
                let mut buckets = vec![Vec::new(); 2049];
                for (i, &count) in popcounts.iter().enumerate() {
                    buckets[count as usize].push(i);
                }
                buckets
            });
            let index = PreparedFingerprintIndex {
                fp_type: FpType::Ecfp4,
                fingerprints: fps.clone(),
                popcounts: popcounts.clone(),
                popcount_buckets: buckets,
            };
            let sorted = index.clone().into_population_sorted();
            assert_eq!(sorted.len(), n);
            let mut all_bits = BitVec2048::new();
            for bit in 0..2048 {
                all_bits.set(bit);
            }
            let queries = [
                BitVec2048::new(),
                fps.get(n / 2).cloned().unwrap_or_default(),
                all_bits,
            ];
            for query in queries {
                for threshold in [
                    0.0,
                    0.5,
                    f64::from_bits(0.5f64.to_bits() + 1),
                    0.7,
                    0.9,
                    0.99,
                    1.0,
                    -1.0,
                    f64::NAN,
                ] {
                    for k in [0, 1, 10, 16, 17, n + 1] {
                        assert_eq!(
                            sorted.search_fp_threshold(&query, threshold, k),
                            index.search_fp_threshold(&query, threshold, k),
                            "n={n} buckets={with_buckets} threshold={threshold} k={k}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn parity_screen_preserves_boundary_hits_and_rechecks_collisions() {
    let mut query = BitVec2048::new();
    let mut boundary = BitVec2048::new();
    let mut rejected = BitVec2048::new();
    let mut collision = BitVec2048::new();
    for bit in 0..17 {
        query.set(bit);
        if bit < 14 {
            boundary.set(bit);
        }
        collision.set(bit + 128);
        rejected.set(bit + 64);
    }
    for bit in 17..20 {
        boundary.set(bit);
    }
    assert_eq!(query.tanimoto(&boundary), 0.7);
    assert_eq!(query.parity_fold_128(), collision.parity_fold_128());
    let fingerprints: Vec<_> = [collision, boundary, query.clone(), rejected]
        .into_iter()
        .cycle()
        .take(5000)
        .collect();
    let index = PreparedFingerprintIndex {
        fp_type: FpType::Ecfp4,
        popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
        fingerprints,
        popcount_buckets: None,
    };
    let sorted = index.clone().into_population_sorted();
    assert_eq!(sorted.parity_folds.len(), sorted.len());
    for threshold in [0.7, f64::from_bits(0.7f64.to_bits() + 1)] {
        for k in [10, 5000] {
            assert_eq!(
                sorted.search_fp_threshold(&query, threshold, k),
                index.search_fp_threshold(&query, threshold, k)
            );
        }
    }
}

#[test]
fn population_sorted_exact_exit_preserves_interleaved_ties() {
    let mut query = BitVec2048::new();
    query.set(1);
    let mut other = BitVec2048::new();
    other.set(2);
    let fingerprints: Vec<_> = (0..9000)
        .map(|i| match i % 3 {
            0 => query.clone(),
            1 => other.clone(),
            _ => BitVec2048::new(),
        })
        .collect();
    let index = PreparedFingerprintIndex {
        fp_type: FpType::Ecfp4,
        popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
        fingerprints,
        popcount_buckets: None,
    };
    let sorted = index.clone().into_population_sorted();
    for query in [query, other, BitVec2048::new()] {
        for k in [0, 1, 10, 16, 17, 1000, 9001] {
            assert_eq!(
                sorted.search_fp_threshold(&query, 1.0, k),
                index.search_fp_threshold(&query, 1.0, k)
            );
        }
    }
}

#[test]
fn population_sorted_keeps_near_identical_threshold_boundaries() {
    let mut query = BitVec2048::new();
    let mut near = BitVec2048::new();
    let mut boundary = BitVec2048::new();
    let mut below = BitVec2048::new();
    for bit in 0..1000 {
        query.set(bit);
        if bit < 999 {
            near.set(bit);
        }
        if bit < 990 {
            boundary.set(bit);
        }
        if bit < 989 {
            below.set(bit);
        }
    }
    near.set(1000);
    let fingerprints = vec![near, boundary, query.clone(), below, BitVec2048::new()];
    let index = PreparedFingerprintIndex {
        fp_type: FpType::Ecfp4,
        popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
        fingerprints,
        popcount_buckets: None,
    };
    let sorted = index.clone().into_population_sorted();
    let next = f64::from_bits(0.99f64.to_bits() + 1);
    for (threshold, expected_ids) in [(0.99, vec![2, 0, 1]), (next, vec![2, 0])] {
        let result = sorted.search_fp_threshold(&query, threshold, 10);
        assert_eq!(result, index.search_fp_threshold(&query, threshold, 10));
        assert_eq!(
            result.iter().map(|&(id, _)| id).collect::<Vec<_>>(),
            expected_ids
        );
    }
}

#[test]
fn population_sorted_intersection_cutoffs_match_at_float_boundaries() {
    for query_count in [0usize, 1, 2, 8, 31, 100, 1024, 2048] {
        let mut query = BitVec2048::new();
        for bit in 0..query_count {
            query.set(bit);
        }
        let mut fingerprints = Vec::new();
        for population in [0usize, 1, 2, 8, 31, 100, 1024, 2048] {
            let low = query_count.saturating_add(population).saturating_sub(2048);
            let high = query_count.min(population);
            for intersection in [low, (low + high) / 2, high] {
                let mut fp = BitVec2048::new();
                for bit in 0..intersection {
                    fp.set(bit);
                }
                for bit in query_count..query_count + population - intersection {
                    fp.set(bit);
                }
                fingerprints.push(fp);
            }
        }
        let index = PreparedFingerprintIndex {
            fp_type: FpType::Ecfp4,
            popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
            fingerprints,
            popcount_buckets: None,
        };
        let sorted = index.clone().into_population_sorted();
        for fp in &index.fingerprints {
            let score = query.tanimoto(fp);
            for threshold in [
                score,
                f64::from_bits(score.to_bits().saturating_sub(1)),
                f64::from_bits(score.to_bits() + 1),
            ] {
                assert_eq!(
                    sorted.search_fp_threshold(&query, threshold, 100),
                    index.search_fp_threshold(&query, threshold, 100),
                    "query={query_count}, threshold={threshold}"
                );
            }
        }
    }
}

#[test]
fn test_nn_self_is_first() {
    let query = benzene();
    let db = vec![ethane(), toluene(), benzene(), naphthalene()];
    let results = nearest_neighbors(&query, &db, 3, FpType::Ecfp4);
    assert!(!results.is_empty());
    // benzene (index 2) should be the closest match to itself
    assert_eq!(results[0].0, 2, "benzene should match itself first");
    assert!(
        (results[0].1 - 1.0).abs() < 1e-9,
        "self-similarity should be 1.0"
    );
}

#[test]
fn test_nn_returns_k_results() {
    let query = benzene();
    let db = vec![ethane(), toluene(), benzene(), naphthalene()];
    let results = nearest_neighbors(&query, &db, 2, FpType::Ecfp4);
    assert!(results.len() <= 2, "should return at most k results");
}

#[test]
fn test_nn_sorted_descending() {
    let query = benzene();
    let db = vec![ethane(), toluene(), benzene(), naphthalene()];
    let results = nearest_neighbors(&query, &db, 4, FpType::Ecfp4);
    for w in results.windows(2) {
        assert!(
            w[0].1 >= w[1].1,
            "results should be sorted by descending Tanimoto"
        );
    }
}

#[test]
fn test_nn_empty_db() {
    let query = benzene();
    let results = nearest_neighbors(&query, &[], 5, FpType::Ecfp4);
    assert!(results.is_empty());
}

#[test]
fn test_nn_k_zero() {
    let query = benzene();
    let db = vec![benzene()];
    let results = nearest_neighbors(&query, &db, 0, FpType::Ecfp4);
    assert!(results.is_empty());
}

#[test]
fn test_nn_from_fp() {
    let query = benzene();
    let db = [ethane(), toluene(), benzene()];
    let query_fp = crate::ecfp::ecfp4(&query);
    let db_fps: Vec<_> = db.iter().map(crate::ecfp::ecfp4).collect();
    let results = nearest_neighbors_from_fp(&query_fp, &db_fps, 3);
    assert!(!results.is_empty());
    assert_eq!(results[0].0, 2, "benzene fp should match itself");
}

#[test]
fn prepared_index_matches_one_shot_search() {
    let query = benzene();
    let db = vec![ethane(), toluene(), benzene(), naphthalene()];
    let expected = nearest_neighbors(&query, &db, 3, FpType::Ecfp4);
    let index = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
    assert_eq!(index.len(), db.len());
    assert!(!index.is_empty());
    assert_eq!(index.fp_type(), FpType::Ecfp4);
    assert_eq!(index.search(&query, 3), expected);
}

#[test]
fn prepared_index_handles_empty_and_zero_k() {
    let query = benzene();
    let empty = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
    assert!(empty.is_empty());
    assert!(empty.search(&query, 5).is_empty());

    let db = vec![benzene()];
    let index = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
    assert!(index.search(&query, 0).is_empty());
}

#[test]
fn test_nn_maccs_type() {
    // With MACCS keys, benzene and toluene may score identically against
    // a benzene query (methyl adds no unique key). Just verify the top result
    // has a high score and ethane (index 2) scores lower than the aromatic mols.
    let query = benzene();
    let db = vec![toluene(), benzene(), ethane()];
    let results = nearest_neighbors(&query, &db, 3, FpType::Maccs);
    assert!(!results.is_empty());
    // Ethane (index 2) should not be the top hit
    assert_ne!(
        results[0].0, 2,
        "ethane should not be the top MACCS hit for benzene"
    );
    // Top hit should have Tanimoto > 0.5
    assert!(
        results[0].1 > 0.5,
        "top MACCS hit should have Tanimoto > 0.5"
    );
}

#[test]
fn top_k_ties_are_ordered_by_database_index() {
    let query = benzene();
    let db = vec![ethane(), benzene(), benzene(), toluene()];
    let results = nearest_neighbors(&query, &db, 3, FpType::Ecfp4);
    assert_eq!(results[0].0, 1);
    assert_eq!(results[1].0, 2);
}

#[test]
fn prepared_index_supports_fallible_rdkit_ecfp4_profile() {
    let query = benzene();
    let db = vec![ethane(), benzene(), toluene()];
    let index = PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4).unwrap();
    assert_eq!(index.fp_type(), FpType::RdkitEcfp4);
    let results = index.try_search(&query, 3).unwrap();
    assert_eq!(results[0].0, 1);
    assert!((results[0].1 - 1.0).abs() < 1e-9);
}

#[test]
fn threshold_search_is_inclusive_and_keeps_zero_scores_at_zero() {
    let query = benzene();
    let db = vec![ethane(), benzene(), toluene()];
    let index = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
    let exact = index.search_threshold(&query, 1.0, 10);
    assert_eq!(exact.len(), 1);
    assert_eq!(exact[0].0, 1);

    let zero = index.search_threshold(&query, 0.0, 10);
    assert_eq!(zero.len(), 3);
    assert_eq!(zero[0].0, 1);
    assert!(zero[1].1 >= zero[2].1);
}

#[test]
fn threshold_search_excludes_a_score_one_ulp_below_the_cutoff() {
    // RDKit 2026.09.1: a two-bit query and one-bit candidate have
    // Tanimoto 0.5, which must fail a threshold of nextafter(0.5, 1.0).
    let mut query = BitVec2048::new();
    query.set(1);
    query.set(2);
    let mut candidate = BitVec2048::new();
    candidate.set(1);
    let index = PreparedFingerprintIndex {
        popcount_buckets: None,
        fp_type: FpType::Ecfp4,
        fingerprints: vec![candidate],
        popcounts: vec![1],
    };
    let cutoff = f64::from_bits(0.5_f64.to_bits() + 1);
    assert_eq!(index.search_fp_threshold(&query, 0.5, 1), vec![(0, 0.5)]);
    assert!(index.search_fp_threshold(&query, cutoff, 1).is_empty());
}

#[test]
fn small_top_k_matches_full_ranking_with_ties_and_empty_fingerprints() {
    let mut fps = Vec::new();
    for i in 0..5000 {
        let mut fp = BitVec2048::new();
        for bit in 0..(i % 25) {
            fp.set((bit * 17 + (i % 7)) % 2048);
        }
        fps.push(fp);
    }
    let index = PreparedFingerprintIndex {
        popcount_buckets: None,
        fp_type: FpType::Ecfp4,
        popcounts: fps.iter().map(BitVec2048::popcount).collect(),
        fingerprints: fps,
    };
    let sorted = index.clone().into_population_sorted();
    for query in [BitVec2048::new(), index.fingerprints[321].clone()] {
        let all = index.search_fp(&query, index.len());
        for k in [1, 2, 10, 16, 17] {
            assert_eq!(index.search_fp(&query, k), all[..k]);
            assert_eq!(index.search_fp_threshold(&query, 0.0, k), all[..k]);
            assert_eq!(sorted.search_fp_threshold(&query, 0.0, k), all[..k]);
        }
    }
}

#[test]
fn popcount_buckets_follow_appends_across_creation_boundary() {
    let mut index =
        PreparedFingerprintIndex::try_new(&vec![ethane(); 4095], FpType::Ecfp4).unwrap();
    assert!(index.popcount_buckets.is_none());
    index.try_push(&benzene()).unwrap();
    assert_eq!(
        index
            .popcount_buckets
            .as_ref()
            .unwrap()
            .iter()
            .map(Vec::len)
            .sum::<usize>(),
        4096
    );
    index.try_push(&toluene()).unwrap();
    for (i, &count) in index.popcounts.iter().enumerate() {
        assert!(index.popcount_buckets.as_ref().unwrap()[count as usize].contains(&i));
    }
    let query = compute_fp(&benzene(), FpType::Ecfp4).unwrap();
    let all = index.search_fp(&query, index.len());
    let expected: Vec<_> = all.into_iter().filter(|(_, score)| *score >= 0.9).collect();
    assert_eq!(
        index.search_fp_threshold(&query, 0.9, index.len()),
        expected
    );
}

#[test]
fn bucketed_threshold_search_matches_full_ranking() {
    let mut index = PreparedFingerprintIndex {
        fp_type: FpType::Ecfp4,
        fingerprints: Vec::new(),
        popcounts: Vec::new(),
        popcount_buckets: Some(vec![Vec::new(); 2049]),
    };
    for i in 0..5000 {
        let mut fp = BitVec2048::new();
        let count = if i % 20 == 0 { i % 7 } else { 40 + i % 20 };
        for bit in 0..count {
            fp.set((bit * 17 + i % 13) % 2048);
        }
        let popcount = fp.popcount();
        index.popcount_buckets.as_mut().unwrap()[popcount as usize].push(i);
        index.popcounts.push(popcount);
        index.fingerprints.push(fp);
    }
    for query in [BitVec2048::new(), index.fingerprints[40].clone()] {
        let all = index.search_fp(&query, index.len());
        for threshold in [
            0.0,
            0.5,
            0.7,
            f64::from_bits(0.7f64.to_bits() + 1),
            0.9,
            1.0,
        ] {
            for k in [1, 10, 5000] {
                let expected: Vec<_> = all
                    .iter()
                    .copied()
                    .filter(|(_, score)| *score >= threshold)
                    .take(k)
                    .collect();
                assert_eq!(index.search_fp_threshold(&query, threshold, k), expected);
            }
        }
    }
}

#[test]
fn threshold_pruning_matches_unfiltered_scores_at_boundaries() {
    let sizes = [0usize, 1, 2, 7, 16, 31, 64, 127, 256, 1024, 2048];
    let mut db = Vec::new();
    for &size in &sizes {
        for offset in [0usize, 11, 500] {
            let mut fp = BitVec2048::new();
            for bit in 0..size {
                fp.set((bit + offset) % 2048);
            }
            db.push(fp);
        }
    }
    let index = PreparedFingerprintIndex {
        popcount_buckets: None,
        fp_type: FpType::Ecfp4,
        popcounts: db.iter().map(BitVec2048::popcount).collect(),
        fingerprints: db,
    };
    for &size in &sizes {
        let mut query = BitVec2048::new();
        for bit in 0..size {
            query.set(bit);
        }
        let all = index.search_fp(&query, index.len());
        for &(_, score) in &all {
            for threshold in [
                score,
                f64::from_bits(score.to_bits().saturating_sub(1)),
                f64::from_bits(score.to_bits() + 1),
            ] {
                if !(0.0..=1.0).contains(&threshold) {
                    continue;
                }
                let expected: Vec<_> = all
                    .iter()
                    .copied()
                    .filter(|(_, s)| *s >= threshold)
                    .collect();
                assert_eq!(
                    index.search_fp_threshold(&query, threshold, index.len()),
                    expected,
                    "query size {size}, threshold {threshold}"
                );
            }
        }
    }
}

#[test]
fn threshold_search_rejects_invalid_thresholds() {
    let query = benzene();
    let index = PreparedFingerprintIndex::new(&[benzene()], FpType::Ecfp4);
    assert!(index.search_threshold(&query, -f64::EPSILON, 10).is_empty());
    assert!(
        index
            .search_threshold(&query, 1.0 + f64::EPSILON, 10)
            .is_empty()
    );
    assert!(index.search_threshold(&query, f64::NAN, 10).is_empty());
}

#[test]
fn top_k_includes_zero_scores_with_stable_database_order() {
    let mut query = BitVec2048::new();
    query.set(1);
    let mut matching = BitVec2048::new();
    matching.set(1);
    let mut disjoint = BitVec2048::new();
    disjoint.set(2);
    let db = [disjoint.clone(), matching, disjoint, BitVec2048::new()];
    let index = PreparedFingerprintIndex {
        popcount_buckets: None,
        fp_type: FpType::Ecfp4,
        fingerprints: db.to_vec(),
        popcounts: db.iter().map(BitVec2048::popcount).collect(),
    };
    let expected = vec![(1, 1.0), (0, 0.0), (2, 0.0), (3, 0.0)];
    assert_eq!(nearest_neighbors_from_fp(&query, &db, 4), expected);
    assert_eq!(index.search_fp(&query, 4), expected);
    assert_eq!(index.search_fp_threshold(&query, 0.0, 4), expected);
    assert_eq!(index.search_fp(&query, 2), expected[..2]);
}

#[test]
fn rdkit_morgan_top_k_retains_disjoint_molecules() {
    // RDKit 2026.09.1 Morgan radius=2, size=2048 gives C/C=1 and
    // C/N=C/O=C/CC=0; top-k must still return the requested four rows.
    let query = parse("C").unwrap();
    let db = ["N", "C", "O", "CC"].map(|s| parse(s).unwrap());
    let index = PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4).unwrap();
    let expected = vec![(1, 1.0), (0, 0.0), (2, 0.0), (3, 0.0)];
    assert_eq!(index.try_search(&query, 4).unwrap(), expected);
    assert_eq!(
        try_nearest_neighbors(&query, &db, 4, FpType::RdkitEcfp4).unwrap(),
        expected
    );
}

fn metal_first_ferrocene() -> Molecule {
    // Outside the RDKit-exact Morgan profile: every Fe-C bond starts at
    // the metal, so RDKit sanitization would rewrite the graph.
    parse("[Fe+2]123456789%10.[CH-]1%11C2=C3C4=C5%11.[CH-]6%12C7=C8C9=C%10%12").unwrap()
}

#[test]
fn fallible_profile_errors_report_database_position_and_query() {
    let bad = metal_first_ferrocene();
    let db = vec![benzene(), bad.clone(), toluene()];
    assert!(matches!(
        PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4),
        Err(PreparedFingerprintError::Database { index: 1, .. })
    ));

    let mut index = PreparedFingerprintIndex::try_new(&[benzene()], FpType::RdkitEcfp4).unwrap();
    assert!(matches!(
        index.try_push(&bad),
        Err(PreparedFingerprintError::Database { index: 1, .. })
    ));
    assert_eq!(index.len(), 1);
    index.try_push(&toluene()).unwrap();
    assert!(matches!(
        index.try_search(&bad, 2),
        Err(PreparedFingerprintError::Query { .. })
    ));
    assert!(matches!(
        index.try_search_threshold(&bad, 0.5, 2),
        Err(PreparedFingerprintError::Query { .. })
    ));
    let threshold_hits = index.try_search_threshold(&benzene(), 1.0, 2).unwrap();
    assert_eq!(threshold_hits, vec![(0, 1.0)]);

    let sorted = index.into_population_sorted();
    assert_eq!(sorted.fp_type(), FpType::RdkitEcfp4);
    assert!(matches!(
        sorted.try_search(&bad, 2),
        Err(PreparedFingerprintError::Query { .. })
    ));
    assert!(matches!(
        sorted.try_search_threshold(&bad, 0.5, 2),
        Err(PreparedFingerprintError::Query { .. })
    ));
    let all = sorted.try_search(&benzene(), 2).unwrap();
    assert!(matches!(
        sorted.try_population_screen_count(&bad, 0.5),
        Err(PreparedFingerprintError::Query { .. })
    ));
    assert_eq!(
        sorted.try_population_screen_count(&bad, f64::NAN).unwrap(),
        None
    );
    assert_eq!(all.len(), 2);
    assert_eq!(all[0], (0, 1.0));
    assert_eq!(all[1].0, 1);
    assert_eq!(
        sorted.try_search_threshold(&benzene(), 1.0, 2).unwrap(),
        vec![(0, 1.0)]
    );
}
#[test]
fn population_screen_count_matches_brute_force_upper_bounds() {
    let molecules: Vec<_> = ["C", "CC", "CCO", "c1ccccc1", "CCN", "C"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let prepared = PreparedFingerprintIndex::try_new(&molecules, FpType::RdkitEcfp4).unwrap();
    let sorted = prepared.clone().into_population_sorted();
    for query in &molecules {
        let fp = compute_fp(query, FpType::RdkitEcfp4).unwrap();
        let q = fp.popcount();
        for threshold in [0.0, 0.1, 0.7, 0.9, 1.0] {
            let brute = prepared
                .popcounts
                .iter()
                .filter(|&&p| {
                    let upper = if q == 0 && p == 0 {
                        1.0
                    } else {
                        f64::from(q.min(p)) / f64::from(q.max(p))
                    };
                    upper >= threshold
                })
                .count();
            let actual = sorted.population_screen_count(&fp, threshold).unwrap();
            assert_eq!(actual, brute);
            assert_eq!(
                sorted
                    .try_population_screen_count(query, threshold)
                    .unwrap(),
                Some(brute)
            );
            assert!(
                sorted
                    .search_fp_threshold(&fp, threshold, molecules.len())
                    .len()
                    <= actual
            );
        }
        for threshold in [f64::NAN, f64::INFINITY, -0.1, 1.1] {
            assert_eq!(sorted.population_screen_count(&fp, threshold), None);
        }
    }
    let zero = BitVec2048::new();
    assert_eq!(
        sorted.population_screen_count(&zero, 0.0),
        Some(molecules.len())
    );
    assert_eq!(
        sorted.population_screen_count(&zero, 1.0),
        Some(prepared.popcounts.iter().filter(|&&p| p == 0).count())
    );
    let empty = PreparedFingerprintIndex::new(&[], FpType::Ecfp4).into_population_sorted();
    assert_eq!(
        empty.population_screen_count(&BitVec2048::new(), 1.0),
        Some(0)
    );
}

#[test]
fn exact_screen_preserves_collisions_and_insertion_order() {
    let mut query = BitVec2048::new();
    query.set(0);
    query.set(128);
    let mut collision = BitVec2048::new();
    collision.set(1);
    collision.set(129);
    assert_eq!(query.parity_fold_128(), collision.parity_fold_128());
    for size in [4095, 4096, 5000] {
        let mut fingerprints = vec![collision.clone(); size];
        fingerprints[10] = query.clone();
        fingerprints[size - 1] = query.clone();
        let index = PreparedFingerprintIndex {
            fp_type: FpType::Ecfp4,
            popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
            fingerprints,
            popcount_buckets: None,
        }
        .into_population_sorted();
        assert_eq!(index.search_fp_threshold(&query, 1.0, 1), vec![(10, 1.0)]);
        assert_eq!(
            index.search_fp_threshold(&query, 1.0, 10),
            vec![(10, 1.0), (size - 1, 1.0)]
        );
        assert!(index.search_fp_threshold(&query, 1.0, 0).is_empty());
    }
}

#[test]
fn prepared_fingerprints_build_the_same_index_as_try_push() {
    let rows: Vec<Molecule> = (0..4200)
        .map(|i| match i % 4 {
            0 => benzene(),
            1 => toluene(),
            2 => naphthalene(),
            _ => parse(&format!("C{}O", "C".repeat(i % 17))).unwrap(),
        })
        .collect();
    for fp_type in [FpType::Ecfp4, FpType::RdkitEcfp4, FpType::Maccs] {
        let pushed = PreparedFingerprintIndex::try_new(&rows, fp_type).unwrap();
        let mut prepared = PreparedFingerprintIndex::new(&[], fp_type);
        prepared.reserve(rows.len());
        for mol in &rows {
            let fp = PreparedFingerprint::try_new(mol, fp_type).unwrap();
            assert_eq!(fp.fp_type(), fp_type);
            prepared.push_prepared(fp);
        }
        assert_eq!(prepared.fingerprints, pushed.fingerprints);
        assert_eq!(prepared.popcounts, pushed.popcounts);
        assert_eq!(prepared.popcount_buckets, pushed.popcount_buckets);
        assert_eq!(prepared.fingerprints.capacity(), rows.len());
    }
}

#[test]
#[should_panic(expected = "profile differs")]
fn prepared_fingerprint_profile_must_match_the_index() {
    let mut index = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
    index.push_prepared(PreparedFingerprint::try_new(&benzene(), FpType::Maccs).unwrap());
}

#[test]
fn low_threshold_top_k_pruning_preserves_exact_hits_and_ties() {
    let mut seed = 0x1234_5678_9abc_def0u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    let mut fps: Vec<BitVec2048> = Vec::new();
    for i in 0..6000 {
        if i % 7 == 0 && !fps.is_empty() {
            fps.push(fps[(i / 7) % fps.len()].clone());
            continue;
        }
        let mut fp = BitVec2048::new();
        for _ in 0..(next() % 180) {
            fp.set((next() % 2048) as usize);
        }
        fps.push(fp);
    }
    let index = PreparedFingerprintIndex {
        fp_type: FpType::Ecfp4,
        popcounts: fps.iter().map(BitVec2048::popcount).collect(),
        fingerprints: fps.clone(),
        popcount_buckets: None,
    };
    let sorted = index.clone().into_population_sorted();
    let mut outside = BitVec2048::new();
    for bit in (0..2048).step_by(3) {
        outside.set(bit);
    }
    assert!(!fps.contains(&outside));
    let exact = &fps[57];
    let expected = index.search_fp_threshold(exact, 0.3, 1);
    let (adaptive, direct) = sorted.adaptive_search_strategy(exact, exact.popcount(), 0.3, true, 1);
    assert!(!adaptive);
    assert_eq!(direct, expected.first().copied());
    let (adaptive, direct) = sorted.adaptive_search_strategy(exact, exact.popcount(), 0.3, true, 5);
    assert!(adaptive && direct.is_none());
    let (adaptive, direct) =
        sorted.adaptive_search_strategy(&outside, outside.popcount(), 0.3, true, 1);
    assert!(!adaptive && direct.is_none());
    for query in [&fps[0], &fps[57], &fps[2048], &fps[5999], &outside] {
        for threshold in [
            0.,
            0.1,
            0.3,
            0.39999999999999997,
            0.4,
            0.5,
            0.6999999999999998,
            0.7,
        ] {
            for k in [1, 5, 16, 17] {
                assert_eq!(
                    sorted.search_fp_threshold(query, threshold, k),
                    index.search_fp_threshold(query, threshold, k),
                    "threshold={threshold}, k={k}"
                );
            }
        }
    }
}
