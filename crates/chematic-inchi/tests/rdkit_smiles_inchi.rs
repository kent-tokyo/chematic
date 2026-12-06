#![cfg(feature = "native-inchi")]
use chematic_inchi::{standard_inchi, standard_inchi_rdkit_smiles_model};

#[test]
fn sanitized_mixed_aromatic_bonds_match_rdkit() {
    let smiles = "CN1CC=C(c2c[nH]c3c=cc(-c4ccsc4)cc23)CC1";
    let mol = chematic_smiles::parse(smiles).unwrap();
    let original = standard_inchi(&mol).unwrap();
    assert_eq!(
        standard_inchi_rdkit_smiles_model(&mol).unwrap(),
        "InChI=1S/C18H16N2S/c1-20-7-4-13(5-8-20)17-11-19-18-3-2-14(10-16(17)18)15-6-9-21-12-15/h4,6,9-12,19H,5,7-8H2,1H3"
    );
    assert_ne!(original, standard_inchi_rdkit_smiles_model(&mol).unwrap());
    assert_eq!(original, standard_inchi(&mol).unwrap());
}

#[test]
fn hydrogen_isotopes_and_specified_stereo_survive_projection() {
    for smiles in [
        "[H]",
        "[2H]",
        "[3H]",
        "[H+]",
        "[H-]",
        "[H][H]",
        "[2H][C@](F)(Cl)Br",
        "[2H]/C=C/[2H]",
        "C[C@@H](O)C(=O)O",
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(
            standard_inchi_rdkit_smiles_model(&mol).unwrap(),
            standard_inchi(&mol).unwrap(),
            "{smiles}"
        );
    }
    let invalid = chematic_smiles::parse("[2H]=C(O)C").unwrap();
    assert!(standard_inchi_rdkit_smiles_model(&invalid).is_err());
}
