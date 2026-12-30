//! Independent bounded enumeration for labeled, non-induced MCS candidates.
use chematic_core::{Atom, BondOrder, Element, Molecule, MoleculeBuilder};
use chematic_perception::with_perceived_aromaticity;
use chematic_smarts::{McsConfig, McsOutcome, find_mcs_order_exact_checked};

const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
#[derive(Clone, Copy, Debug)]
struct Graph {
    edges: u8,
    atoms: u8,
    double: u8,
    /// Bonds that aromaticity perception relabels before the search.
    aromatic: u8,
}
impl Graph {
    fn perceived(mut self) -> Self {
        let mol = build(self, [0, 1, 2, 3]);
        let perceived = with_perceived_aromaticity(&mol);
        for (_, bond) in perceived.bonds() {
            let ends = (bond.atom1.0 as usize, bond.atom2.0 as usize);
            if bond.order == BondOrder::Aromatic {
                self.aromatic |= 1 << EDGES.iter().position(|&edge| edge == ends).unwrap();
            }
        }
        self
    }
    fn label(self, edge: usize) -> u8 {
        if self.aromatic & (1 << edge) != 0 {
            2
        } else {
            (self.double >> edge) & 1
        }
    }
}
fn build(spec: Graph, order: [usize; 4]) -> Molecule {
    let mut b = MoleculeBuilder::new();
    let mut atoms = [None; 4];
    for (i, slot) in atoms.iter_mut().enumerate() {
        let original = order.iter().position(|&p| p == i).unwrap();
        let element = if spec.atoms & (1 << original) == 0 {
            Element::C
        } else {
            Element::N
        };
        *slot = Some(b.add_atom(Atom::new(element)));
    }
    for (n, (a, c)) in EDGES.iter().copied().enumerate() {
        if spec.edges & (1 << n) != 0 {
            let bond = if spec.double & (1 << n) == 0 {
                BondOrder::Single
            } else {
                BondOrder::Double
            };
            b.add_bond(atoms[order[a]].unwrap(), atoms[order[c]].unwrap(), bond)
                .unwrap();
        }
    }
    b.build()
}
fn common(a: Graph, b: Graph, map: [usize; 4], i: usize, j: usize) -> bool {
    let find = |x, y| {
        EDGES
            .iter()
            .position(|&(p, q)| (p == x && q == y) || (p == y && q == x))
            .unwrap()
    };
    let first = find(i, j);
    let second = find(map[i], map[j]);
    a.edges & (1 << first) != 0 && b.edges & (1 << second) != 0 && a.label(first) == b.label(second)
}
fn oracle(a: Graph, b: Graph) -> (usize, usize) {
    let mut best = (0, 0);
    for x in 0..4 {
        for y in 0..4 {
            for z in 0..4 {
                for w in 0..4 {
                    let map = [x, y, z, w];
                    if (0..4).any(|i| (i + 1..4).any(|j| map[i] == map[j])) {
                        continue;
                    }
                    for subset in 1u8..16 {
                        if (0..4).any(|i| {
                            subset & (1 << i) != 0
                                && ((a.atoms >> i) & 1) != ((b.atoms >> map[i]) & 1)
                        }) {
                            continue;
                        }
                        let mut reached = subset & subset.wrapping_neg();
                        let mut bonds = 0;
                        for &(i, j) in &EDGES {
                            if subset & (1 << i) != 0
                                && subset & (1 << j) != 0
                                && common(a, b, map, i, j)
                            {
                                bonds += 1;
                            }
                        }
                        loop {
                            let prev = reached;
                            for &(i, j) in &EDGES {
                                if subset & (1 << i) != 0
                                    && subset & (1 << j) != 0
                                    && common(a, b, map, i, j)
                                    && reached & ((1 << i) | (1 << j)) != 0
                                {
                                    reached |= (1 << i) | (1 << j);
                                }
                            }
                            if prev == reached {
                                break;
                            }
                        }
                        if reached == subset {
                            best = best.max((subset.count_ones() as usize, bonds));
                        }
                    }
                }
            }
        }
    }
    best
}
#[test]
fn seeded_labeled_graphs_match_exhaustive_mapping_oracle() {
    let mut state = 0x7021_9834_5191_03a5u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for case in 0..2048 {
        let a = Graph {
            edges: next() as u8 & 63,
            atoms: next() as u8 & 15,
            double: next() as u8 & 63,
            aromatic: 0,
        }
        .perceived();
        let b = Graph {
            edges: next() as u8 & 63,
            atoms: next() as u8 & 15,
            double: next() as u8 & 63,
            aromatic: 0,
        }
        .perceived();
        let expected = oracle(a, b);
        let left = build(a, [0, 1, 2, 3]);
        let right = build(b, [3, 1, 0, 2]);
        match find_mcs_order_exact_checked(&[&left, &right], &McsConfig::default()) {
            McsOutcome::Exhaustive(query) => assert_eq!(
                (query.atoms.len(), query.bonds.len()),
                expected,
                "case {case} {a:?} {b:?}"
            ),
            other => panic!("incomplete case {case}: {other:?}"),
        }
    }
}
