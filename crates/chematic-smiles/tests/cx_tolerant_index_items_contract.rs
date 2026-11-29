use chematic_core::{BondIdx, BondOrder};
use chematic_smiles::parse_cxsmiles;

#[test]
fn malformed_index_items_are_skipped() {
    let zero = parse_cxsmiles("CC.N |Z:x,0|").unwrap();
    assert_eq!(zero.mol.bond(BondIdx(0)).order, BondOrder::Zero);
    let wavy = parse_cxsmiles("CC=CC |w:x,1|").unwrap();
    assert_eq!(wavy.wavy_bonds, vec![BondIdx(1)]);
}

#[test]
fn a_trailing_escape_in_a_label_is_kept() {
    let cx = parse_cxsmiles("*C |$R\\$|").unwrap();
    assert_eq!(cx.atom_labels[0].as_deref(), Some("R\\"));
}
