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
