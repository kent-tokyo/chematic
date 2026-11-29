//! The checked square-planar embedder returns a conformer, its planarity
//! measure and the stereo check count for each numbered SP centre.
use chematic_3d::rdkit_embed::RdkitEmbedOptions;
use chematic_3d::square_planar_checked::{
    SquarePlanarCheckedConfig, rdkit_embed_square_planar_checked,
};
use chematic_3d::square_planar_embedding::SquarePlanarEmbedConfig;

#[test]
fn numbered_square_planar_centres_embed_under_the_loosest_limit() {
    let config = SquarePlanarCheckedConfig {
        angles: SquarePlanarEmbedConfig::default(),
        max_unit_triple_product: 1.0,
    };
    for smiles in [
        "[Pt@SP1](F)(Cl)(Br)I",
        "[Pt@SP2](F)(Cl)(Br)I",
        "[Pt@SP3](F)(Cl)(Br)I",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let result = rdkit_embed_square_planar_checked(&mol, &RdkitEmbedOptions::default(), config);
        match result {
            Ok(r) => {
                assert!((0.0..=1.0).contains(&r.max_unit_triple_product), "{smiles}");
                assert_eq!(r.embedding.coords.len(), mol.atom_count());
            }
            Err(e) => panic!("{smiles}: {e}"),
        }
    }
}

#[test]
fn retry_reports_whether_tightened_bounds_were_needed() {
    use chematic_3d::square_planar_embedding::rdkit_embed_square_planar_with_retry;
    let mol = chematic_smiles::parse("[Pt@SP1](F)(Cl)(Br)I").unwrap();
    let run = |seed| {
        let options = RdkitEmbedOptions {
            random_seed: seed,
            ..Default::default()
        };
        rdkit_embed_square_planar_with_retry(&mol, &options, SquarePlanarEmbedConfig::default())
            .unwrap()
    };
    let first_try = run(2);
    assert_eq!(first_try.attempts, 1);
    assert!(!first_try.used_tightened_bounds && first_try.initial_rejection.is_none());
    let retried = run(0);
    assert_eq!(retried.attempts, 2);
    assert!(retried.used_tightened_bounds && retried.initial_rejection.is_some());
}
