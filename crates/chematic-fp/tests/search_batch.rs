use chematic_fp::bitvec::BitVec2048;
use chematic_fp::search::{FpType, PreparedFingerprintIndex};
use chematic_fp::search_batch::{
    BatchSearchLimits, FingerprintQuery, search_population_sorted_batch, search_prepared_batch,
};

#[test]
fn batch_preserves_individual_scores_order_and_ties() {
    let molecules: Vec<_> = ["CCO", "C", "CCN", "CCO", "N"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let index = PreparedFingerprintIndex::try_new(&molecules, FpType::Ecfp4).unwrap();
    let sorted = index.clone().into_population_sorted();
    let a = chematic_fp::ecfp4(&molecules[0]);
    let b = BitVec2048::new();
    let queries = [
        FingerprintQuery {
            fingerprint: &a,
            threshold: 1.,
            k: 1,
        },
        FingerprintQuery {
            fingerprint: &b,
            threshold: 0.,
            k: 5,
        },
        FingerprintQuery {
            fingerprint: &a,
            threshold: 0.7,
            k: 0,
        },
    ];
    let limits = BatchSearchLimits {
        max_queries: 3,
        max_results_per_query: 5,
        max_total_results: 6,
    };
    let original = search_prepared_batch(&index, &queries, limits).unwrap();
    let reordered = search_population_sorted_batch(&sorted, &queries, limits).unwrap();
    for (i, q) in queries.iter().enumerate() {
        assert_eq!(
            original[i],
            index.search_fp_threshold(q.fingerprint, q.threshold, q.k)
        );
        assert_eq!(original[i], reordered[i]);
    }
    assert_eq!(original[0], [(0, 1.0)]);
}

#[test]
fn batch_rejects_invalid_thresholds_and_work_limits() {
    let index = PreparedFingerprintIndex::try_new(&[], FpType::Ecfp4).unwrap();
    let a = BitVec2048::new();
    let q = FingerprintQuery {
        fingerprint: &a,
        threshold: 0.5,
        k: 2,
    };
    let limits = BatchSearchLimits {
        max_queries: 1,
        max_results_per_query: 2,
        max_total_results: 2,
    };
    assert!(search_prepared_batch(&index, &[], limits).is_err());
    assert!(search_prepared_batch(&index, &[q, q], limits).is_err());
    assert!(
        search_prepared_batch(
            &index,
            &[FingerprintQuery {
                threshold: f64::NAN,
                ..q
            }],
            limits
        )
        .is_err()
    );
    assert!(search_prepared_batch(&index, &[FingerprintQuery { k: 3, ..q }], limits).is_err());
    assert!(
        search_prepared_batch(
            &index,
            &[q],
            BatchSearchLimits {
                max_total_results: 1,
                ..limits
            }
        )
        .is_err()
    );
}
