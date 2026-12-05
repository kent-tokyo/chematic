//! Expected strings are RDKit 2026.09.3's `MolToCXSmiles(MolFromSmiles(s))`.

use crate::{parse_cxsmiles, rdkit_cx_smiles};

fn rdkit_cx(input: &str) -> String {
    let cx = parse_cxsmiles(input).expect("parse");
    rdkit_cx_smiles(&cx.mol, &Default::default()).expect("write")
}

#[test]
fn biaryl_wedge_round_trips() {
    let s = "Cc1ccccc1-c1ccccc1C |wU:6.6|";
    assert_eq!(rdkit_cx(s), s);
}

#[test]
fn axes_sharing_an_atom_keep_the_parsed_bond_direction() {
    // The wedge for one axis sits on the other axis, which RDKit's parser
    // reverses; that orientation decides the written wedges.
    assert_eq!(
        rdkit_cx("Cc1ccccc1C(=O)c1ccccc1C |wD:7.7,wU:7.9|"),
        "Cc1ccccc1C(=O)c1ccccc1C |wD:7.7,7.9|"
    );
    assert_eq!(
        rdkit_cx("Cc1ccccc1C(=O)c1ccccc1C |wD:7.9,wU:7.7|"),
        "Cc1ccccc1C(=O)c1ccccc1C |wU:7.7,7.9|"
    );
}

#[test]
fn wedge_replaces_double_bond_direction() {
    assert_eq!(
        rdkit_cx("C/C=C/C=C/C(=O)N1CCN(c2nc(N)c3cc(OC)c(OC)cc3n2)CC1 |wU:5.4|"),
        "C/C=C/C=CC(=O)N1CCN(c2nc(N)c3cc(OC)c(OC)cc3n2)CC1 |wU:5.4|"
    );
}

#[test]
fn small_ring_bond_is_not_an_axis() {
    let cx = parse_cxsmiles("O=C1NCCN(c2cccnc2)N1 |wU:5.4|").expect("parse");
    assert_eq!(cx.mol.atropisomers().len(), 1);
    assert_eq!(
        rdkit_cx_smiles(&cx.mol, &Default::default()).expect("write"),
        "O=C1NCCN(c2cccnc2)N1 |wU:5.4|"
    );
}

#[test]
fn untagged_molecule_writes_no_wedges() {
    assert_eq!(rdkit_cx("Cc1ccccc1-c1ccccc1C"), "Cc1ccccc1-c1ccccc1C");
}
