//! Which atoms carry lone-pair stereo parity, and RDKit's ring-closure bond order.

use chematic_core::{AtomIdx, BondIdx};
use chematic_smiles::parse;

#[test]
fn three_coordinate_sulfur_and_phosphorus_carry_lone_pair_parity() {
    for (smiles, centre, expected) in [
        ("C[S@+](CC)CCC", 1, true),
        ("C[P@](CC)CCC", 1, true),
        ("C[S@](=O)CC", 1, false),
        ("C[C@H](O)CC", 1, false),
    ] {
        let mol = parse(smiles).unwrap();
        assert_eq!(
            mol.has_smiles_lone_pair_parity(AtomIdx(centre)),
            expected,
            "{smiles}"
        );
    }
}

#[test]
fn every_bond_is_visited_once_in_rdkit_order() {
    let mol = parse("C1CC2CCC1C2").unwrap();
    let mut seen = Vec::new();
    mol.for_each_bond_in_rdkit_order(|bond| seen.push(bond));
    seen.sort_unstable_by_key(|bond: &BondIdx| bond.0);
    assert_eq!(
        seen,
        (0..mol.bond_count() as u32)
            .map(BondIdx)
            .collect::<Vec<_>>()
    );
}
