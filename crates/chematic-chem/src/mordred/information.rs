//! Neighbourhood information content (IC, TIC, SIC, BIC, CIC, MIC, ZMIC)
//! over the hydrogen-explicit Kekulé graph.

use chematic_core::{AtomIdx, BondOrder, Molecule};
use rustc_hash::FxHashMap;

use super::matrices::bond_order;
use super::{Context, Values};
use crate::rdkit_descriptor_list::estate::rdkit_atomic_number;

const MAX_ORDER: usize = 5;

pub(super) fn mass(mol: &Molecule, idx: AtomIdx) -> f64 {
    use chematic_core::atomic_weight::{rdkit_average_atomic_weight, rdkit_isotope_mass};
    let atom = mol.atom(idx);
    match atom.isotope {
        None | Some(0) => rdkit_average_atomic_weight(atom.element),
        Some(isotope) => rdkit_isotope_mass(atom.element, isotope),
    }
}

/// The paths of one atom's breadth-first tree: `(atom, code)` per leaf.
struct Tree {
    seen: Vec<bool>,
    leaves: Vec<(usize, Vec<u32>, bool)>,
}

impl Tree {
    fn expand(&mut self, adj: &[Vec<(usize, u32)>], label: &[u32]) {
        let mut next = Vec::with_capacity(self.leaves.len() * 2);
        let mut reached = Vec::new();
        for (atom, code, open) in self.leaves.drain(..) {
            let mut grew = false;
            if open {
                for &(b, bond) in &adj[atom] {
                    if !self.seen[b] {
                        let mut child = code.clone();
                        child.extend([bond, label[b]]);
                        next.push((b, child, true));
                        reached.push(b);
                        grew = true;
                    }
                }
            }
            if !grew {
                next.push((atom, code, false));
            }
        }
        for b in reached {
            self.seen[b] = true;
        }
        self.leaves = next;
    }
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    let mol = &ctx.full;
    let n = mol.atom_count();
    let kekule = ctx.kekule_full.as_ref();
    let adj: Vec<Vec<(usize, u32)>> = (0..n)
        .map(|i| {
            mol.neighbors(AtomIdx(i as u32))
                .map(|(b, bond)| {
                    let order = kekule.map_or(BondOrder::Single, |k| k[bond.0 as usize]);
                    (b.0 as usize, bond_order(order) as u32)
                })
                .collect()
        })
        .collect();
    let z: Vec<u32> = (0..n)
        .map(|i| rdkit_atomic_number(mol, AtomIdx(i as u32)))
        .collect();
    let label: Vec<u32> = (0..n).map(|i| (z[i] << 8) | adj[i].len() as u32).collect();
    let bond_sum: Option<f64> = kekule.map(|k| k.iter().map(|&o| bond_order(o)).sum());
    let mut trees: Vec<Tree> = (0..n)
        .map(|i| {
            let mut seen = vec![false; n];
            seen[i] = true;
            Tree {
                seen,
                leaves: vec![(i, vec![label[i]], true)],
            }
        })
        .collect();
    let mut classes: Vec<u32> = z.clone();
    for order in 0..=MAX_ORDER {
        if order > 0 {
            let mut ids: FxHashMap<Vec<Vec<u32>>, u32> = FxHashMap::default();
            for (i, tree) in trees.iter_mut().enumerate() {
                tree.expand(&adj, &label);
                let mut code: Vec<Vec<u32>> =
                    tree.leaves.iter().map(|(_, c, _)| c.clone()).collect();
                code.sort_unstable();
                let id = ids.len() as u32;
                classes[i] = *ids.entry(code).or_insert(id);
            }
        }
        // `(class size, a member)` of each class, in a fixed order.
        let mut groups: FxHashMap<u32, (u32, usize)> = FxHashMap::default();
        for (i, &class) in classes.iter().enumerate() {
            let group = groups.entry(class).or_insert((0, i));
            group.0 += 1;
            group.1 = i;
        }
        let mut groups: Vec<(u32, usize)> = groups.into_values().collect();
        groups.sort_unstable_by_key(|g| g.1);
        let (mut ic, mut mic, mut zmic) = (0.0, 0.0, 0.0);
        for (size, member) in groups {
            let p = f64::from(size) / n as f64;
            let term = p * p.log2();
            ic -= term;
            mic -= mass(mol, AtomIdx(member as u32)) * term;
            zmic -= f64::from(size * z[member]) * term;
        }
        let atoms = n as f64;
        let ratio = |d: f64| if d == 0.0 { f64::NAN } else { ic / d };
        let needs_kekule = |v: f64| if kekule.is_some() { v } else { f64::NAN };
        out.set(&format!("IC{order}"), needs_kekule(ic));
        out.set(&format!("TIC{order}"), needs_kekule(atoms * ic));
        out.set(&format!("SIC{order}"), needs_kekule(ratio(atoms.log2())));
        out.set(
            &format!("BIC{order}"),
            bond_sum.map_or(
                f64::NAN,
                |b| {
                    if b <= 0.0 { f64::NAN } else { ratio(b.log2()) }
                },
            ),
        );
        out.set(&format!("CIC{order}"), needs_kekule(atoms.log2() - ic));
        out.set(&format!("MIC{order}"), needs_kekule(mic));
        out.set(&format!("ZMIC{order}"), needs_kekule(zmic));
    }
}
