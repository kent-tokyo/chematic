use chematic_core::{Atom, BondIdx, BondOrder, Element, MoleculeBuilder};
use chematic_smiles::cx::write_cxsmiles_bond_indices_checked;
use chematic_smiles::{parse_cxsmiles, write_cxsmiles, write_with_atom_order};

#[test]
fn cx_bond_metadata_follows_writer_bond_order_after_graph_edits() {
    let mut cx = parse_cxsmiles("C(O)(F)N").unwrap();
    let mut builder = MoleculeBuilder::new();
    let carbon = builder.add_atom(Atom::new(Element::C));
    let oxygen = builder.add_atom(Atom::new(Element::O));
    let fluorine = builder.add_atom(Atom::new(Element::F));
    let nitrogen = builder.add_atom(Atom::new(Element::N));
    builder
        .add_bond(carbon, nitrogen, BondOrder::Single)
        .unwrap();
    builder.add_bond(carbon, oxygen, BondOrder::Zero).unwrap();
    let wave = builder
        .add_bond(nitrogen, fluorine, BondOrder::Single)
        .unwrap();
    cx.mol = builder.build();
    cx.wavy_bonds = vec![wave];
    let (_, order) = write_with_atom_order(&cx.mol);
    assert_ne!(order, vec![carbon, oxygen, fluorine, nitrogen]);
    let output = write_cxsmiles_bond_indices_checked(&cx).unwrap();
    assert_eq!(output, write_cxsmiles(&cx));
    let roundtrip = parse_cxsmiles(&output).unwrap();
    let mut zero = Vec::new();
    for (_, bond) in roundtrip.mol.bonds() {
        if bond.order == BondOrder::Zero {
            zero.push((order[bond.atom1.0 as usize], order[bond.atom2.0 as usize]));
        }
    }
    assert_eq!(zero.len(), 1);
    assert!(zero[0] == (carbon, oxygen) || zero[0] == (oxygen, carbon));
    assert_eq!(roundtrip.wavy_bonds.len(), 1);
    let bond = roundtrip.mol.bond(BondIdx(roundtrip.wavy_bonds[0].0));
    let endpoints = [order[bond.atom1.0 as usize], order[bond.atom2.0 as usize]];
    assert!(endpoints.contains(&nitrogen) && endpoints.contains(&fluorine));
}

#[test]
fn cx_bond_indices_follow_ring_closure_emission() {
    let mut cx = parse_cxsmiles("C(O)(C)N").unwrap();
    let mut builder = MoleculeBuilder::new();
    let carbon = builder.add_atom(Atom::new(Element::C));
    let oxygen = builder.add_atom(Atom::new(Element::O));
    let ring_carbon = builder.add_atom(Atom::new(Element::C));
    let nitrogen = builder.add_atom(Atom::new(Element::N));
    builder
        .add_bond(carbon, nitrogen, BondOrder::Single)
        .unwrap();
    builder.add_bond(carbon, oxygen, BondOrder::Zero).unwrap();
    let wave = builder
        .add_bond(nitrogen, ring_carbon, BondOrder::Single)
        .unwrap();
    builder
        .add_bond(ring_carbon, carbon, BondOrder::Single)
        .unwrap();
    cx.mol = builder.build();
    cx.wavy_bonds = vec![wave];
    let (_, order) = write_with_atom_order(&cx.mol);
    let output = write_cxsmiles(&cx);
    let parsed = parse_cxsmiles(&output).unwrap();
    let (_, zero) = parsed
        .mol
        .bonds()
        .find(|(_, bond)| bond.order == BondOrder::Zero)
        .unwrap();
    let zero_ends = [order[zero.atom1.0 as usize], order[zero.atom2.0 as usize]];
    assert!(zero_ends.contains(&carbon) && zero_ends.contains(&oxygen));
    let bond = parsed.mol.bond(parsed.wavy_bonds[0]);
    let wave_ends = [order[bond.atom1.0 as usize], order[bond.atom2.0 as usize]];
    assert!(wave_ends.contains(&nitrogen) && wave_ends.contains(&ring_carbon));
}

#[test]
fn checked_writer_reports_unmappable_bonds() {
    let mut cx = parse_cxsmiles("C(F)C").unwrap();
    let mut builder = MoleculeBuilder::new();
    let fluorine = builder.add_atom(Atom::new(Element::F));
    let carbon1 = builder.add_atom(Atom::new(Element::C));
    let carbon2 = builder.add_atom(Atom::new(Element::C));
    let wave = builder
        .add_bond(fluorine, carbon1, BondOrder::Single)
        .unwrap();
    builder
        .add_bond(fluorine, carbon2, BondOrder::Single)
        .unwrap();
    cx.mol = builder.build();
    cx.wavy_bonds = vec![wave];
    assert!(write_cxsmiles_bond_indices_checked(&cx).is_err());
    assert!(!write_cxsmiles(&cx).is_empty());
}

#[test]
fn checked_writer_rejects_invalid_wavy_index() {
    let mut cx = parse_cxsmiles("CC").unwrap();
    cx.wavy_bonds = vec![BondIdx(99)];
    assert!(write_cxsmiles_bond_indices_checked(&cx).is_err());
}
