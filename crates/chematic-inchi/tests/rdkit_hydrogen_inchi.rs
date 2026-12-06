#![cfg(feature = "native-inchi")]
use chematic_inchi::{standard_inchi, standard_inchi_rdkit_hydrogen_model};

#[test]
fn explicit_hydrogen_model_matches_rdkit_smiles_removal() {
    let m = chematic_smiles::parse("[H]=C(O)C").unwrap();
    let before = standard_inchi(&m).unwrap();
    assert_eq!(
        standard_inchi_rdkit_hydrogen_model(&m).unwrap(),
        "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3"
    );
    assert_ne!(before, standard_inchi_rdkit_hydrogen_model(&m).unwrap());
    assert_eq!(standard_inchi(&m).unwrap(), before);
}

#[test]
fn regular_hydrogens_and_isotopes_remain_supported() {
    for smiles in [
        "CCO",
        "[H]C(O)C",
        "[2H]C(O)C",
        "[H][C@](F)(Cl)Br",
        "[2H][C@](F)(Cl)Br",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(
            standard_inchi_rdkit_hydrogen_model(&mol).unwrap(),
            standard_inchi(&mol).unwrap(),
            "{smiles}"
        );
    }
    let invalid = chematic_smiles::parse("[2H]=C(O)C").unwrap();
    assert!(standard_inchi_rdkit_hydrogen_model(&invalid).is_err());
}
