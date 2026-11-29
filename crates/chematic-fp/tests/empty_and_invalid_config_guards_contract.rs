use chematic_core::MoleculeBuilder;
use chematic_fp::{
    BitVec2048, RdkitPathConfig, RdkitTorsionConfig, RdkitTorsionError, nearest_neighbors_from_fp,
    pattern_fp, rdkit_path_fp_with_config, rdkit_torsion_config,
};

#[test]
fn empty_molecules_and_databases_yield_empty_results() {
    let empty = MoleculeBuilder::new().build();
    assert_eq!(pattern_fp(&empty).popcount(), 0);
    assert_eq!(
        rdkit_path_fp_with_config(&empty, &RdkitPathConfig::default()).popcount(),
        0
    );
    let query = BitVec2048::new();
    assert!(nearest_neighbors_from_fp(&query, &[], 3).is_empty());
    assert!(nearest_neighbors_from_fp(&query, std::slice::from_ref(&query), 0).is_empty());
}

#[test]
fn torsion_config_rejects_bit_width_and_count_bounds() {
    let mol = chematic_smiles::parse("CCCC").unwrap();
    let zero_bits = RdkitTorsionConfig {
        nbits: 0,
        ..Default::default()
    };
    assert!(matches!(
        rdkit_torsion_config(&mol, &zero_bits),
        Err(RdkitTorsionError::InvalidBitWidth)
    ));
    let bad_bounds = RdkitTorsionConfig {
        count_bounds: Some(vec![]),
        ..Default::default()
    };
    assert!(matches!(
        rdkit_torsion_config(&mol, &bad_bounds),
        Err(RdkitTorsionError::InvalidCountBounds)
    ));
}
