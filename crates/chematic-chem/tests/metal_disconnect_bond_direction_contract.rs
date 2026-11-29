use chematic_chem::{StandardizationPipeline, StandardizeOptions};
use chematic_core::{Atom, BondIdx, BondOrder, Element, MoleculeBuilder};

#[test]
fn metal_disconnection_keeps_directional_bond_annotations() {
    let mut builder = MoleculeBuilder::new();
    let f = builder.add_atom(Atom::new(Element::F));
    let c1 = builder.add_atom(Atom::new(Element::C));
    let c2 = builder.add_atom(Atom::new(Element::C));
    let o = builder.add_atom(Atom::new(Element::O));
    let na = builder.add_atom(Atom::new(Element::from_symbol("Na").unwrap()));
    let directional = builder.add_bond(f, c1, BondOrder::Single).unwrap();
    builder.add_bond(c1, c2, BondOrder::Double).unwrap();
    builder.add_bond(c2, o, BondOrder::Single).unwrap();
    builder.add_bond(o, na, BondOrder::Single).unwrap();
    builder.set_bond_direction(directional, BondOrder::Up);
    builder.set_bond_direction_anchor(directional, c1);
    let mol = builder.build();
    let (out, _) = StandardizationPipeline::new(StandardizeOptions::default()).run(&mol);
    let kept = (0..out.bond_count())
        .map(|i| BondIdx(i as u32))
        .find(|&b| out.bond_direction(b).is_some());
    assert!(
        kept.is_some(),
        "directional annotation must survive disconnection"
    );
}
