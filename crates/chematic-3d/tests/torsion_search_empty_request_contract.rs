use chematic_3d::rdkit_embed::{
    RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_best_gradient,
    etkdg_embed_multiple_confs_mmff_corrected_fallback,
    etkdg_embed_multiple_confs_mmff_torsion_search_with_pool,
};

#[test]
fn zero_conformer_quality_profiles_stay_empty() {
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("CO").unwrap());
    let options = RdkitEmbedOptions::default();
    assert!(
        etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(&mol, 0, 0, &options, 10)
            .unwrap()
            .is_empty()
    );
    assert!(
        etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(&mol, 2, 1, &options, 10).is_err()
    );
    assert!(
        etkdg_embed_multiple_confs_mmff_best_gradient(&mol, 0, &options, 10)
            .unwrap()
            .is_empty()
    );
    assert!(
        etkdg_embed_multiple_confs_mmff_corrected_fallback(&mol, 0, &options, 10, 1)
            .unwrap()
            .is_empty()
    );
}
