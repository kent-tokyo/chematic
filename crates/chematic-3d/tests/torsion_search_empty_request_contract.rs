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

#[test]
fn torsion_search_never_raises_the_best_energy() {
    use chematic_3d::rdkit_embed::etkdg_embed_multiple_confs_mmff_torsion_search;
    let mol = chematic_chem::add_hydrogens(&chematic_smiles::parse("OCCCCCC(=O)NCC").unwrap());
    let options = RdkitEmbedOptions {
        random_seed: 7,
        ..RdkitEmbedOptions::default()
    };
    let best = |confs: &[chematic_3d::rdkit_embed::RdkitMmffConformer]| {
        confs
            .iter()
            .filter(|c| c.status == 0)
            .map(|c| c.energy)
            .fold(f64::INFINITY, f64::min)
    };
    // No minimization budget: the quality ensemble is returned untouched.
    let untouched = etkdg_embed_multiple_confs_mmff_torsion_search(&mol, 2, &options, 0).unwrap();
    assert_eq!(
        untouched
            .iter()
            .map(|c| c.energy.to_bits())
            .collect::<Vec<_>>(),
        etkdg_embed_multiple_confs_mmff_best_gradient(&mol, 2, &options, 0)
            .unwrap()
            .iter()
            .map(|c| c.energy.to_bits())
            .collect::<Vec<_>>()
    );
    // Too few steps to converge: nothing qualifies as a torsion-move source.
    let short = etkdg_embed_multiple_confs_mmff_torsion_search(&mol, 2, &options, 3).unwrap();
    assert!(short.iter().all(|c| c.status != 0));
    let quality = etkdg_embed_multiple_confs_mmff_best_gradient(&mol, 2, &options, 500).unwrap();
    let searched = etkdg_embed_multiple_confs_mmff_torsion_search(&mol, 2, &options, 500).unwrap();
    assert!(best(&searched) <= best(&quality));
}
