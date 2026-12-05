#![cfg(feature = "native-inchi")]
use chematic_inchi::{InchiError, standard_inchi};
use chematic_smiles::parse;

#[test]
fn preserves_graph_on_aromatic_recovery() {
    for (smiles, expected) in [
        (
            "CC[C]C(C)c1cbcc[se]1O",
            "InChI=1S/C9H13BOSe/c1-3-4-8(2)9-7-10-5-6-12(9)11/h5-8,11H,3H2,1-2H3",
        ),
        (
            "Cc1c[c]([Pt])c(Oc2ccc(O)cc2CC(=O)O)s(Cl)c1",
            "InChI=1S/C14H12ClO4S.Pt/c1-9-2-5-14(20(15)8-9)19-12-4-3-11(16)6-10(12)7-13(17)18;/h2-4,6,8,16H,7H2,1H3,(H,17,18);",
        ),
    ] {
        let mol = parse(smiles).unwrap();
        let before = mol.clone();
        assert_eq!(standard_inchi(&mol).unwrap(), expected, "{smiles}");
        assert_eq!(
            mol.atoms().collect::<Vec<_>>(),
            before.atoms().collect::<Vec<_>>()
        );
        assert_eq!(
            mol.bonds().collect::<Vec<_>>(),
            before.bonds().collect::<Vec<_>>()
        );
    }
}

#[test]
fn refuses_when_normalization_would_change_other_information() {
    for smiles in [
        "NN1C(=O)c2c(cc3ccc[c]c3n[C@H]3CC[C@@H](n4cc2c2ccccc24)O3)C1=O",
        "NN1C(=O)c2c(cc3ccc[c]c3n[C@@H]3CC[C@H](n4cc2c2ccccc24)O3)C1=O",
        "CCCN(CCC)c1cc(C)-nc(N(CC)c2ccc(C(C)C)cc2Br)n1",
        "c1cc[c](CC(N(C)Cc2cc(-c3occn3)ccc2-c2c(S(Nc3o-nc(C)c3C)(=O)=O)cccc2)=O)cc1",
    ] {
        let mol = parse(smiles).unwrap();
        assert!(
            matches!(standard_inchi(&mol), Err(InchiError::KekulizationFailed(_))),
            "{smiles}"
        );
    }
}
