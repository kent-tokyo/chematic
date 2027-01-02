//! Chi connectivity indices over connected bond subgraphs, and the Kier
//! shape indices that count its paths.

use chematic_core::AtomIdx;

use super::properties::property;
use super::{Context, Values};

const MAX_ORDER: usize = 7;
const CHAIN: usize = 0;
const PATH: usize = 1;
const CLUSTER: usize = 2;
const PATH_CLUSTER: usize = 3;

#[derive(Clone, Copy, Default)]
struct Sum {
    count: u64,
    value: [f64; 2],
    missing: [bool; 2],
}

struct Walk<'a> {
    ends: Vec<[usize; 2]>,
    adjacent: Vec<Vec<usize>>,
    weight: [&'a [f64]; 2],
    degree: Vec<u8>,
    atoms: Vec<usize>,
    /// How many chosen bonds touch each bond (itself included).
    near: Vec<u32>,
    /// `sums[order][kind]`.
    sums: [[Sum; 4]; MAX_ORDER + 1],
}

impl Walk<'_> {
    fn add(&mut self, bond: usize) {
        for atom in self.ends[bond] {
            if self.degree[atom] == 0 {
                self.atoms.push(atom);
            }
            self.degree[atom] += 1;
        }
        self.near[bond] += 1;
        for &b in &self.adjacent[bond] {
            self.near[b] += 1;
        }
    }

    fn remove(&mut self, bond: usize) {
        self.near[bond] -= 1;
        for &b in &self.adjacent[bond] {
            self.near[b] -= 1;
        }
        for atom in self.ends[bond].into_iter().rev() {
            self.degree[atom] -= 1;
            if self.degree[atom] == 0 {
                self.atoms.pop();
            }
        }
    }

    fn record(&mut self, order: usize) {
        let (mut branch, mut two) = (false, false);
        let mut product = [1.0f64; 2];
        for &a in &self.atoms {
            two |= self.degree[a] == 2;
            branch |= self.degree[a] > 2;
            product[0] *= self.weight[0][a];
            product[1] *= self.weight[1][a];
        }
        let kind = if order >= self.atoms.len() {
            CHAIN
        } else if !branch {
            PATH
        } else if two {
            PATH_CLUSTER
        } else {
            CLUSTER
        };
        let sum = &mut self.sums[order][kind];
        sum.count += 1;
        for (p, &value) in product.iter().enumerate() {
            if value <= 0.0 || value.is_nan() {
                sum.missing[p] = true;
            } else {
                sum.value[p] += 1.0 / value.sqrt();
            }
        }
    }

    /// Every connected bond set that contains the chosen ones, whose other
    /// bonds are above `root` and come from `frontier` or its neighbours.
    fn extend(&mut self, root: usize, order: usize, mut frontier: Vec<usize>) {
        self.record(order);
        if order == MAX_ORDER {
            return;
        }
        while let Some(bond) = frontier.pop() {
            let mut next = frontier.clone();
            next.extend(
                self.adjacent[bond]
                    .iter()
                    .copied()
                    .filter(|&b| b > root && self.near[b] == 0),
            );
            self.add(bond);
            self.extend(root, order + 1, next);
            self.remove(bond);
        }
    }
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    let mol = ctx.heavy;
    let n = mol.atom_count();
    // Missing properties make every product missing.
    let delta = property(mol, "d").unwrap_or_else(|| vec![f64::NAN; n]);
    let valence = property(mol, "dv").unwrap_or_else(|| vec![f64::NAN; n]);
    let ends: Vec<[usize; 2]> = mol
        .bonds()
        .map(|(_, b)| [b.atom1.0 as usize, b.atom2.0 as usize])
        .collect();
    let mut at_atom = vec![Vec::new(); n];
    for (i, e) in ends.iter().enumerate() {
        for &a in e {
            at_atom[a].push(i);
        }
    }
    let adjacent: Vec<Vec<usize>> = ends
        .iter()
        .enumerate()
        .map(|(i, e)| {
            e.iter()
                .flat_map(|&a| at_atom[a].iter().copied())
                .filter(|&b| b != i)
                .collect()
        })
        .collect();
    let bonds = ends.len();
    let mut walk = Walk {
        ends,
        adjacent,
        weight: [&delta, &valence],
        degree: vec![0; n],
        atoms: Vec::new(),
        near: vec![0; bonds],
        sums: [[Sum::default(); 4]; MAX_ORDER + 1],
    };
    for root in 0..bonds {
        let frontier = walk.adjacent[root]
            .iter()
            .copied()
            .filter(|&b| b > root)
            .collect();
        walk.add(root);
        walk.extend(root, 1, frontier);
        walk.remove(root);
    }
    for a in 0..n {
        let sum = &mut walk.sums[0][PATH];
        sum.count += 1;
        for (p, value) in [delta[a], valence[a]].into_iter().enumerate() {
            if value <= 0.0 || value.is_nan() {
                sum.missing[p] = true;
            } else {
                sum.value[p] += 1.0 / value.sqrt();
            }
        }
    }
    for (p, suffix) in ["d", "dv"].into_iter().enumerate() {
        let value = |order: usize, kind: usize| {
            let sum = walk.sums[order][kind];
            if sum.missing[p] {
                f64::NAN
            } else {
                sum.value[p]
            }
        };
        for order in 3..=7 {
            out.set(&format!("Xch-{order}{suffix}"), value(order, CHAIN));
        }
        for order in 3..=6 {
            out.set(&format!("Xc-{order}{suffix}"), value(order, CLUSTER));
        }
        for order in 4..=6 {
            out.set(&format!("Xpc-{order}{suffix}"), value(order, PATH_CLUSTER));
        }
        for order in 0..=7 {
            let x = value(order, PATH);
            let count = walk.sums[order][PATH].count;
            out.set(&format!("Xp-{order}{suffix}"), x);
            out.set(
                &format!("AXp-{order}{suffix}"),
                if count == 0 {
                    f64::NAN
                } else {
                    x / count as f64
                },
            );
        }
    }
    let atoms = (0..n)
        .filter(|&a| mol.atom(AtomIdx(a as u32)).element.atomic_number() != 0)
        .count() as f64;
    for order in 1..=3 {
        let p = walk.sums[order][PATH].count as f64;
        let a = atoms;
        let max = match order {
            1 => 0.5 * a * (a - 1.0),
            2 => 0.5 * (a - 1.0) * (a - 2.0),
            _ if n.is_multiple_of(2) => 0.25 * (a - 2.0) * (a - 2.0),
            _ => 0.25 * (a - 1.0) * (a - 3.0),
        };
        let scale = if order == 3 { 4.0 } else { 2.0 };
        out.set(
            &format!("Kier{order}"),
            if p == 0.0 {
                f64::NAN
            } else {
                scale * max * (a - order as f64) / (p * p)
            },
        );
    }
}
