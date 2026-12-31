//! Query and generic labels turn atoms into wildcards.

use chematic_core::atom::{GenericLabel, QueryLabel};
use chematic_core::{Atom, AtomIdx, Element, MoleculeBuilder};

#[test]
fn labelled_atoms_become_wildcards() {
    let mut builder = MoleculeBuilder::new();
    builder.add_atom(Atom::new(Element::C));
    builder.add_atom(Atom::new(Element::C));
    let mut mol = builder.build();
    mol.set_query_label(AtomIdx(0), QueryLabel::AnyGroup);
    mol.set_generic_label(AtomIdx(1), GenericLabel::Q);
    assert!(mol.atom(AtomIdx(0)).wildcard);
    assert!(mol.atom(AtomIdx(1)).wildcard);
}
