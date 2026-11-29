//! Bond perception from coordinates upgrades a bond twice when both ends
//! still lack valence: N≡N and H–C≡N come out as triple bonds.

use chematic_3d::{DetermineError, Point3, determine_bonds};
use chematic_core::{BondOrder, Element};

fn orders(atoms: &[(Element, Point3)]) -> Vec<BondOrder> {
    let mol = determine_bonds(atoms, 0.4).unwrap();
    mol.bonds().map(|(_, b)| b.order).collect()
}

#[test]
fn dinitrogen_is_a_triple_bond() {
    let atoms = [
        (Element::N, Point3::new(0.0, 0.0, 0.0)),
        (Element::N, Point3::new(1.10, 0.0, 0.0)),
    ];
    assert_eq!(orders(&atoms), vec![BondOrder::Triple]);
}

#[test]
fn hydrogen_cyanide_has_a_triple_bond() {
    let atoms = [
        (Element::H, Point3::new(-1.07, 0.0, 0.0)),
        (Element::C, Point3::new(0.0, 0.0, 0.0)),
        (Element::N, Point3::new(1.16, 0.0, 0.0)),
    ];
    let bonds = orders(&atoms);
    assert!(bonds.contains(&BondOrder::Triple), "{bonds:?}");
}

#[test]
fn empty_input_is_refused() {
    let Err(err) = determine_bonds(&[], 0.4) else {
        panic!("empty input must be refused");
    };
    assert_eq!(err, DetermineError::EmptyMolecule);
    assert_eq!(err.to_string(), "empty molecule");
}
