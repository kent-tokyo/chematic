use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
use chematic_fp::graph_features::{GraphError, GraphLimits, SCHEMA_VERSION, graph_batch};

fn limits() -> GraphLimits {
    GraphLimits {
        max_molecules: 20,
        max_atoms: 100,
        max_directed_edges: 200,
    }
}

#[test]
fn batches_atom_properties_direction_and_boundaries() {
    let mut a = MoleculeBuilder::new();
    let c = a.add_atom(Atom::organic(Element::C));
    let o = a.add_atom(Atom::bracket(
        Element::O,
        Some(18),
        chematic_core::Chirality::None,
        1,
        -1,
        None,
    ));
    a.add_bond(c, o, BondOrder::Dative).unwrap();
    let a = a.build();
    let mut b = MoleculeBuilder::new();
    let x = b.add_atom(Atom::wildcard());
    let n = b.add_atom(Atom::organic(Element::N));
    b.add_bond(x, n, BondOrder::QueryAny).unwrap();
    let b = b.build();
    let batch = graph_batch(&[&a, &b], limits()).unwrap();
    assert_eq!(SCHEMA_VERSION, "chematic-graph-v1");
    assert_eq!(batch.graph_ptr, [0, 2, 4]);
    assert_eq!(
        batch.atom_features,
        [
            [6, 0, 0, 0, -1, 1],
            [8, 18, -1, 0, 1, 1],
            [0, 0, 0, 0, 0, 1],
            [7, 0, 0, 0, -1, 1]
        ]
    );
    assert_eq!(batch.edge_index, [[0, 1], [1, 0], [2, 3], [3, 2]]);
    assert_eq!(batch.edge_features, [[9, 1], [9, -1], [10, 0], [10, 0]]);
    assert!(batch.edge_index.iter().all(|&[i, j]| (i < 2) == (j < 2)));
}

#[test]
fn permuting_atoms_permutates_features_and_edges() {
    fn molecule(reverse: bool) -> chematic_core::Molecule {
        let mut b = MoleculeBuilder::new();
        let elems = if reverse {
            [Element::O, Element::C]
        } else {
            [Element::C, Element::O]
        };
        let x = b.add_atom(Atom::organic(elems[0]));
        let y = b.add_atom(Atom::organic(elems[1]));
        b.add_bond(x, y, BondOrder::Double).unwrap();
        b.build()
    }
    let a = molecule(false);
    let b = molecule(true);
    let a = graph_batch(&[&a], limits()).unwrap();
    let b = graph_batch(&[&b], limits()).unwrap();
    assert_eq!(a.atom_features[0], b.atom_features[1]);
    assert_eq!(a.atom_features[1], b.atom_features[0]);
    assert_eq!(a.edge_index, b.edge_index);
    assert_eq!(a.edge_features, b.edge_features);
}

#[test]
fn explicit_limits_and_empty_graph() {
    let mut b = MoleculeBuilder::new();
    let x = b.add_atom(Atom::organic(Element::C));
    let y = b.add_atom(Atom::organic(Element::O));
    b.add_bond(x, y, BondOrder::Single).unwrap();
    let mol = b.build();
    assert!(matches!(
        graph_batch(
            &[&mol],
            GraphLimits {
                max_molecules: 0,
                ..limits()
            }
        ),
        Err(GraphError::MoleculeLimit)
    ));
    assert!(matches!(
        graph_batch(
            &[&mol],
            GraphLimits {
                max_atoms: 1,
                ..limits()
            }
        ),
        Err(GraphError::AtomLimit)
    ));
    assert!(matches!(
        graph_batch(
            &[&mol],
            GraphLimits {
                max_directed_edges: 1,
                ..limits()
            }
        ),
        Err(GraphError::EdgeLimit)
    ));
    let empty = graph_batch(&[], limits()).unwrap();
    assert_eq!(empty.graph_ptr, [0]);
}

#[test]
fn every_stored_bond_order_has_a_distinct_code() {
    let orders = [
        BondOrder::Single,
        BondOrder::Double,
        BondOrder::Triple,
        BondOrder::Quadruple,
        BondOrder::Aromatic,
        BondOrder::Up,
        BondOrder::Down,
        BondOrder::Zero,
        BondOrder::Dative,
        BondOrder::QueryAny,
        BondOrder::QuerySingleOrDouble,
        BondOrder::QuerySingleOrAromatic,
        BondOrder::QueryDoubleOrAromatic,
    ];
    let mut b = MoleculeBuilder::new();
    let mut previous = b.add_atom(Atom::organic(Element::C));
    for order in orders {
        let next = b.add_atom(Atom::organic(Element::C));
        b.add_bond(previous, next, order).unwrap();
        previous = next;
    }
    let mol = b.build();
    let batch = graph_batch(&[&mol], limits()).unwrap();
    let mut codes: Vec<i64> = batch.edge_features.iter().map(|e| e[0]).collect();
    codes.sort_unstable();
    codes.dedup();
    assert_eq!(codes, (1..=13).collect::<Vec<_>>());
    assert!(!GraphError::EdgeLimit.to_string().is_empty());
}
