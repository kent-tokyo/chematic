//! Ring counts over the symmetrized SSSR, plain and fused.

use super::{Context, Values};
use crate::rdkit_descriptor_list::estate::rdkit_atomic_number;

struct Ring {
    size: usize,
    aromatic: bool,
    hetero: bool,
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    let mol = ctx.heavy;
    let sets: Vec<Vec<u32>> = super::rings(mol)
        .into_iter()
        .map(|ring| {
            let mut atoms: Vec<u32> = ring.iter().map(|a| a.0).collect();
            atoms.sort_unstable();
            atoms.dedup();
            atoms
        })
        .collect();
    // Ring systems: components of rings sharing two or more atoms, only those
    // with at least two rings.
    let mut parent: Vec<usize> = (0..sets.len()).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let mut joined = vec![false; sets.len()];
    for i in 0..sets.len() {
        for j in i + 1..sets.len() {
            let shared = sets[i]
                .iter()
                .filter(|a| sets[j].binary_search(a).is_ok())
                .count();
            if shared >= 2 {
                joined[i] = true;
                joined[j] = true;
                let (a, b) = (root(&mut parent, i), root(&mut parent, j));
                parent[a] = b;
            }
        }
    }
    let mut systems: std::collections::BTreeMap<usize, std::collections::BTreeSet<u32>> =
        Default::default();
    for i in 0..sets.len() {
        if joined[i] {
            let r = root(&mut parent, i);
            systems
                .entry(r)
                .or_default()
                .extend(sets[i].iter().copied());
        }
    }
    let describe = |atoms: &mut dyn Iterator<Item = u32>| {
        let mut ring = Ring {
            size: 0,
            aromatic: true,
            hetero: false,
        };
        for a in atoms {
            let idx = chematic_core::AtomIdx(a);
            ring.size += 1;
            ring.aromatic &= mol.atom(idx).aromatic;
            ring.hetero |= rdkit_atomic_number(mol, idx) != 6;
        }
        ring
    };
    let plain: Vec<Ring> = sets
        .iter()
        .map(|s| describe(&mut s.iter().copied()))
        .collect();
    let fused: Vec<Ring> = systems
        .values()
        .map(|s| describe(&mut s.iter().copied()))
        .collect();
    for (rings, fused_mark, first) in [(&plain, "", 3), (&fused, "F", 4)] {
        for (aromatic, arom_mark) in [(None, ""), (Some(true), "a"), (Some(false), "A")] {
            for (hetero, hetero_mark) in [(false, ""), (true, "H")] {
                let matching = rings
                    .iter()
                    .filter(|r| aromatic.is_none_or(|a| r.aromatic == a) && (!hetero || r.hetero));
                let mut sizes = [0usize; 13];
                let (mut all, mut greater) = (0usize, 0usize);
                for r in matching {
                    all += 1;
                    if r.size >= 12 {
                        greater += 1;
                    }
                    if r.size <= 12 {
                        sizes[r.size] += 1;
                    }
                }
                let suffix = format!("{fused_mark}{arom_mark}{hetero_mark}Ring");
                out.set(&format!("n{suffix}"), all as f64);
                for n in first..=12 {
                    out.set(&format!("n{n}{suffix}"), sizes[n] as f64);
                }
                out.set(&format!("nG12{suffix}"), greater as f64);
            }
        }
    }
}
