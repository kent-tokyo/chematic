//! Differential top-k search on a pinned real-molecule corpus. This checks
//! exact rankings, not performance at production data sizes.
use chematic_fp::{
    ecfp4,
    search::{FpType, PreparedFingerprintIndex},
};

#[test]
fn low_threshold_topk_matches_exhaustive_ranking_for_real_molecules() {
    let corpus = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
    ));
    let molecules: Vec<_> = corpus
        .lines()
        .map(|line| chematic_smiles::parse(line.split_whitespace().next().unwrap()).unwrap())
        .collect();
    assert_eq!(molecules.len(), 10_000);
    let fingerprints: Vec<_> = molecules.iter().map(ecfp4).collect();
    let index = PreparedFingerprintIndex::new(&molecules, FpType::Ecfp4).into_population_sorted();
    let outside = chematic_smiles::parse("CC1=CC(=O)C=CC1=O").unwrap();
    for query in [
        ecfp4(&molecules[0]),
        ecfp4(&molecules[1234]),
        ecfp4(&molecules[9999]),
        ecfp4(&outside),
    ] {
        let mut exhaustive: Vec<_> = fingerprints
            .iter()
            .enumerate()
            .map(|(i, fp)| (i, query.tanimoto(fp)))
            .collect();
        exhaustive.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        for threshold in [
            0.0,
            0.3,
            0.5,
            f64::from_bits(0.7f64.to_bits() - 1),
            0.7,
            1.0,
        ] {
            for k in [1, 10, 16, 17] {
                let expected: Vec<_> = exhaustive
                    .iter()
                    .copied()
                    .filter(|(_, score)| *score >= threshold)
                    .take(k)
                    .collect();
                assert_eq!(
                    index.search_fp_threshold(&query, threshold, k),
                    expected,
                    "threshold={threshold}, k={k}"
                );
            }
        }
    }
}
