use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
use chematic_smiles::{parse_cxsmiles, write_cxsmiles, write_with_atom_order};

#[test]
fn cx_atom_metadata_follows_writer_atom_order_after_graph_edits() {
    let mut cx = parse_cxsmiles(
        "C(O)(F)N |$carbon;oxygen;fluorine;nitrogen$,atomProp:1.kind.oxygen,^1:1,3|",
    )
    .unwrap();
    let mut builder = MoleculeBuilder::new();
    let carbon = builder.add_atom(Atom::new(Element::C));
    let oxygen = builder.add_atom(Atom::new(Element::O));
    let fluorine = builder.add_atom(Atom::new(Element::F));
    let nitrogen = builder.add_atom(Atom::new(Element::N));
    builder
        .add_bond(carbon, nitrogen, BondOrder::Single)
        .unwrap();
    builder
        .add_bond(carbon, fluorine, BondOrder::Single)
        .unwrap();
    builder.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    cx.mol = builder.build();
    let (_, order) = write_with_atom_order(&cx.mol);
    assert_ne!(order, vec![carbon, oxygen, fluorine, nitrogen]);
    let roundtrip = parse_cxsmiles(&write_cxsmiles(&cx)).unwrap();
    for (position, atom) in order.iter().enumerate() {
        assert_eq!(
            roundtrip.atom_labels[position],
            cx.atom_labels[atom.0 as usize]
        );
        assert_eq!(
            roundtrip.atom_radicals[position],
            cx.atom_radicals[atom.0 as usize]
        );
    }
    assert_eq!(roundtrip.atom_props.len(), 1);
    let property = &roundtrip.atom_props[0];
    assert_eq!(order[property.atom.0 as usize], oxygen);
    assert_eq!((&*property.key, &*property.value), ("kind", "oxygen"));
}
