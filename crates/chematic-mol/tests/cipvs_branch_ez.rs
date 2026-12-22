//! A double bond whose two substituents differ only by E/Z further out
//! (CIP Validation Suite VS191, 2D drawing).

use chematic_mol::parse_mol;
use chematic_smiles::parse;

const DRAWING: &str = include_str!("fixtures/branch-ez/VS191.mol");
const SMILES: &str = r"C/C=C\C/C(=C\[C@H](C=C(C/C=C\C)C/C=C\C)O)/C/C=C/C";

// Compared as CIP labels: the canonical writer may spell one molecule
// differently from another atom order.
fn labels(mol: &chematic_core::Molecule) -> Vec<String> {
    let mut out: Vec<String> =
        chematic_chem::cip::assign_cip_with_mode(mol, chematic_chem::cip::CipMode::Accurate)
            .unwrap()
            .assignments
            .iter()
            .map(|(_, code)| format!("{code:?}"))
            .collect();
    out.sort();
    out
}

#[test]
fn branches_told_apart_by_ez_keep_the_double_bond_between_them() {
    let (mol, _) = parse_mol(DRAWING).unwrap();
    let want = labels(&parse(SMILES).unwrap());
    assert_eq!(labels(&mol), want);
}
