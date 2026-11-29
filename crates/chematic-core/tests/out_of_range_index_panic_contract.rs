//! Indexed accessors panic with a clear message on out-of-range indices.
use chematic_core::{AtomIdx, BondIdx, Molecule};

fn ethane() -> Molecule {
    let mut b = chematic_core::MoleculeBuilder::new();
    let c1 = b.add_atom(chematic_core::Atom::new(chematic_core::Element::C));
    let c2 = b.add_atom(chematic_core::Atom::new(chematic_core::Element::C));
    b.add_bond(c1, c2, chematic_core::BondOrder::Single)
        .unwrap();
    b.build()
}

#[test]
#[should_panic(expected = "atom index out of range")]
fn atom_out_of_range_panics() {
    let _ = ethane().atom(AtomIdx(9));
}

#[test]
#[should_panic(expected = "bond index out of range")]
fn bond_out_of_range_panics() {
    let _ = ethane().bond(BondIdx(9));
}

#[test]
#[should_panic(expected = "atom index out of range")]
fn neighbors_out_of_range_panics() {
    let _ = ethane().neighbors(AtomIdx(9)).count();
}

#[test]
#[should_panic(expected = "atom index out of range")]
fn degree_out_of_range_panics() {
    let _ = ethane().degree(AtomIdx(9));
}

#[test]
fn bonds_to_missing_atoms_are_refused_and_missing_bonds_ignored() {
    use chematic_core::{BondOrder, MolError};
    let mut b = chematic_core::MoleculeBuilder::new();
    let c = b.add_atom(chematic_core::Atom::new(chematic_core::Element::C));
    assert_eq!(
        b.add_bond(AtomIdx(5), c, BondOrder::Single),
        Err(MolError::InvalidAtomIdx(AtomIdx(5)))
    );
    let mut mol = ethane();
    assert_eq!(
        mol.add_bond(AtomIdx(0), AtomIdx(7), BondOrder::Single),
        Err(MolError::InvalidAtomIdx(AtomIdx(7)))
    );
    mol.remove_bond(BondIdx(42));
    assert_eq!(mol.bond_count(), 1);
}
