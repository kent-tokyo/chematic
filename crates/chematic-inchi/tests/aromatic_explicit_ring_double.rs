#![cfg(feature = "native-inchi")]

use chematic_inchi::standard_inchi;
use chematic_smiles::parse;

#[test]
fn explicit_aromatic_ring_double_keeps_neighboring_pi_bonds() {
    for (smiles, expected) in [
        ("c1=cc=cc=c1", "InChI=1S/C6/c1-2-4-6-5-3-1"),
        ("c1ccc=cc1", "InChI=1S/C6H4/c1-2-4-6-5-3-1/h1-4H"),
        ("c(C)1cccc-c=1", "InChI=1S/C7H8/c1-7-5-3-2-4-6-7/h2-6H,1H3"),
        ("[cH]1cccc-c=1", "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H"),
        ("c1ccccc1", "InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H"),
        ("c1cc-ncc1", "InChI=1S/C5H5N/c1-2-4-6-5-3-1/h1-5H"),
    ] {
        assert_eq!(
            standard_inchi(&parse(smiles).unwrap()).unwrap(),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn fused_heterocycle_keeps_existing_tautomer() {
    let smiles = "c12ccc(cc=1nc1ccccc1c2Nc1ccc(cc1)NS(C)(=O)=O)[N+]([O-])=O";
    assert_eq!(
        standard_inchi(&parse(smiles).unwrap()).unwrap(),
        "InChI=1S/C20H16N4O4S/c1-29(27,28)23-14-8-6-13(7-9-14)21-20-16-4-2-3-5-18(16)22-19-12-15(24(25)26)10-11-17(19)20/h2-12,23H,1H3,(H,21,22)"
    );
}
