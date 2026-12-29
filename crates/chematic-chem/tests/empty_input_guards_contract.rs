use chematic_chem::substruct_library::SubstructLibrary;
use chematic_chem::{
    approximate_sa_score, butina_cluster, esol_solubility, identify_functional_groups,
    logd_profile, logd_simple, maxmin_picks,
};
use chematic_core::{Molecule, MoleculeBuilder};

fn empty() -> Molecule {
    MoleculeBuilder::new().build()
}

#[test]
fn empty_collections_and_molecules_short_circuit() {
    let sim = |_: &Molecule, _: &Molecule| 1.0;
    assert!(maxmin_picks(&[], 3, sim).is_empty());
    assert!(butina_cluster(&[], 0.65, sim).is_empty());
    assert!(identify_functional_groups(&empty()).is_empty());
    assert_eq!(approximate_sa_score(&empty()), 10.0);
    assert!(esol_solubility(&empty()).is_finite());
}

#[test]
fn single_step_logd_profile_uses_the_midpoint() {
    let mol = chematic_smiles::parse("CC(=O)O").unwrap();
    let profile = logd_profile(&mol, 2.0, 8.0, 1);
    assert_eq!(profile, vec![(5.0, logd_simple(&mol, 5.0))]);
}

#[test]
fn library_collects_from_an_iterator() {
    let library: SubstructLibrary = ["CCO", "c1ccccc1"]
        .into_iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let hits = library.screen(&chematic_smiles::parse("O").unwrap());
    assert_eq!(hits, vec![0]);
}
