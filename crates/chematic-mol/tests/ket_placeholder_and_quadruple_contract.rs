use chematic_core::{Atom, AtomIdx, BondOrder, Element, MoleculeBuilder};
use chematic_mol::{parse_ket, write_ket};

#[test]
fn ket_r_group_labels_are_placeholder_carbons() {
    for label in ["*", "R", "R1", "R#"] {
        let input = format!(
            r#"{{"atoms":[{{"label":"{label}","location":[0,0,0]}},{{"label":"O","location":[1,0,0]}}],"bonds":[{{"type":1,"atoms":[0,1]}}]}}"#
        );
        let (molecule, _) = parse_ket(&input).unwrap();
        assert_eq!(molecule.atom(AtomIdx(0)).element, Element::C, "{label}");
    }
    let input = r#"{"atoms":[{"label":"Rx","location":[0,0,0]}],"bonds":[]}"#;
    assert!(parse_ket(input).is_err());
}

#[test]
fn ket_writer_downgrades_unrepresentable_bond_orders_to_single() {
    let mut builder = MoleculeBuilder::new();
    let a = builder.add_atom(Atom::new(Element::C));
    let b = builder.add_atom(Atom::new(Element::C));
    builder.add_bond(a, b, BondOrder::Quadruple).unwrap();
    let molecule = builder.build();
    let text = write_ket(&molecule, &[(0.0, 0.0), (1.0, 0.0)]);
    let (reread, _) = parse_ket(&text).unwrap();
    assert_eq!(reread.bonds().next().unwrap().1.order, BondOrder::Single);
}
