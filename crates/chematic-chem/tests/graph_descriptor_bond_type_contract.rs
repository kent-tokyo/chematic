use chematic_chem::{balaban_j, bertz_ct, ipc};
use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

fn chain(order: BondOrder) -> chematic_core::Molecule {
    let mut builder = MoleculeBuilder::new();
    let a = builder.add_atom(Atom::new(Element::C));
    let b = builder.add_atom(Atom::new(Element::C));
    let c = builder.add_atom(Atom::new(Element::C));
    let d = builder.add_atom(Atom::new(Element::C));
    builder.add_bond(a, b, BondOrder::Single).unwrap();
    builder.add_bond(b, c, order).unwrap();
    builder.add_bond(c, d, BondOrder::Single).unwrap();
    builder.build()
}

#[test]
fn quadruple_and_zero_order_bonds_have_finite_graph_descriptors() {
    for order in [BondOrder::Quadruple, BondOrder::Zero] {
        let mol = chain(order);
        assert!(balaban_j(&mol).is_finite(), "{order:?}");
        assert!(bertz_ct(&mol).is_finite(), "{order:?}");
    }
}

#[test]
fn long_chains_use_pairwise_summation() {
    let mol = chematic_smiles::parse(&"C".repeat(200)).unwrap();
    assert!(balaban_j(&mol).is_finite());
    assert!(bertz_ct(&mol).is_finite());
    assert!(!ipc(&mol).is_nan());
}
