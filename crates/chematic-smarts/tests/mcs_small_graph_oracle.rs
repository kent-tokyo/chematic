//! Exhaustive independent oracle for unlabeled simple graphs on four vertices.
//! All common edges under each injective mapping are available; a connected
//! common subgraph is valid even when it omits edges from either input.
use chematic_core::{Atom, BondOrder, Element, Molecule, MoleculeBuilder};
use chematic_smarts::{McsConfig, McsOutcome, find_mcs_with_config_checked};

const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

fn graph(mask: u8, order: [usize; 4]) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    let atoms: Vec<_> = (0..4)
        .map(|_| builder.add_atom(Atom::new(Element::C)))
        .collect();
    for (bit, (a, b)) in EDGES.iter().copied().enumerate() {
        if mask & (1 << bit) != 0 {
            builder
                .add_bond(atoms[order[a]], atoms[order[b]], BondOrder::Single)
                .unwrap();
        }
    }
    builder.build()
}

fn edge(mask: u8, a: usize, b: usize) -> bool {
    EDGES
        .iter()
        .position(|&(x, y)| (a == x && b == y) || (a == y && b == x))
        .is_some_and(|i| mask & (1 << i) != 0)
}

fn oracle(a: u8, b: u8) -> (usize, usize) {
    let mut best = (0, 0);
    for x in 0..4 {
        for y in 0..4 {
            for z in 0..4 {
                for w in 0..4 {
                    let mapping = [x, y, z, w];
                    if (0..4).any(|i| (i + 1..4).any(|j| mapping[i] == mapping[j])) {
                        continue;
                    }
                    for subset in 1u8..16 {
                        let mut reached = subset & subset.wrapping_neg();
                        let mut common_edges = 0;
                        for &(i, j) in &EDGES {
                            if subset & (1 << i) != 0
                                && subset & (1 << j) != 0
                                && edge(a, i, j)
                                && edge(b, mapping[i], mapping[j])
                            {
                                common_edges += 1;
                            }
                        }
                        loop {
                            let previous = reached;
                            for &(i, j) in &EDGES {
                                if subset & (1 << i) != 0
                                    && subset & (1 << j) != 0
                                    && edge(a, i, j)
                                    && edge(b, mapping[i], mapping[j])
                                    && reached & ((1 << i) | (1 << j)) != 0
                                {
                                    reached |= (1 << i) | (1 << j);
                                }
                            }
                            if reached == previous {
                                break;
                            }
                        }
                        if reached == subset {
                            best = best.max((subset.count_ones() as usize, common_edges));
                        }
                    }
                }
            }
        }
    }
    best
}

#[test]
fn all_four_vertex_simple_graph_pairs_match_independent_enumeration() {
    for a in 0..64 {
        for b in 0..64 {
            let expected = oracle(a, b);
            let left = graph(a, [0, 1, 2, 3]);
            let right = graph(b, [3, 1, 0, 2]);
            match find_mcs_with_config_checked(&[&left, &right], &McsConfig::default()) {
                McsOutcome::Exhaustive(query) => assert_eq!(
                    (query.atoms.len(), query.bonds.len()),
                    expected,
                    "graphs {a:06b} and {b:06b}"
                ),
                other => panic!("unexpected incomplete result for {a:06b}, {b:06b}: {other:?}"),
            }
        }
    }
}
