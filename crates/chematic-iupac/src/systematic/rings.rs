//! Ring systems of a molecule and the ways each can be numbered.

use crate::parse::ring_systems::{RingSystem, SYSTEMS, TRIAZOLES};
use chematic_core::{AtomIdx, BondOrder, Molecule};
use std::collections::HashSet;

/// How one ring system is spelled.
pub(super) struct Ring {
    pub(super) atoms: Vec<AtomIdx>,
    /// The name without a final `e`, and whether that `e` exists.
    pub(super) stem: String,
    pub(super) e: bool,
    /// Atom by locant (`numbering[i]` has locant `i + 1`), one entry per way
    /// of numbering. Unnumbered fusion atoms follow the numbered ones.
    pub(super) numberings: Vec<Vec<AtomIdx>>,
    pub(super) numbered: usize,
    /// Whether hydrogen positions can need saying (`1H-`, `dihydro`).
    pub(super) unsaturated_parent: bool,
    pub(super) benzene: bool,
    /// One ring of carbons, so that every position is alike.
    pub(super) carbocycle: bool,
}

/// The ring systems of `mol`: rings that share atoms, grouped.
pub(super) fn systems(mol: &Molecule) -> Vec<Vec<AtomIdx>> {
    let mut groups: Vec<HashSet<AtomIdx>> = Vec::new();
    for ring in chematic_perception::find_sssr(mol).rings() {
        let mut merged: HashSet<AtomIdx> = ring.iter().copied().collect();
        groups.retain(|group| {
            let touches = !group.is_disjoint(&merged);
            if touches {
                merged.extend(group.iter().copied());
            }
            !touches
        });
        groups.push(merged);
    }
    groups
        .into_iter()
        .map(|g| {
            let mut atoms: Vec<AtomIdx> = g.into_iter().collect();
            atoms.sort_by_key(|a| a.0);
            atoms
        })
        .collect()
}

fn inner_bonds(mol: &Molecule, atoms: &[AtomIdx]) -> Vec<(AtomIdx, AtomIdx, BondOrder)> {
    mol.bonds()
        .filter(|(_, b)| atoms.contains(&b.atom1) && atoms.contains(&b.atom2))
        .map(|(_, b)| (b.atom1, b.atom2, b.order))
        .collect()
}

/// Every way to lay the atoms of `system` over `atoms`.
fn matches(mol: &Molecule, atoms: &[AtomIdx], system: &RingSystem) -> Vec<Vec<AtomIdx>> {
    let bonds: Vec<(usize, usize)> = system.bonds().collect();
    let mut found = Vec::new();
    if atoms.len() != system.elements.len() || inner_bonds(mol, atoms).len() != bonds.len() {
        return found;
    }
    let mut placed = Vec::new();
    extend(mol, atoms, system.elements, &bonds, &mut placed, &mut found);
    found
}

fn extend(
    mol: &Molecule,
    atoms: &[AtomIdx],
    elements: &[u8],
    bonds: &[(usize, usize)],
    placed: &mut Vec<AtomIdx>,
    found: &mut Vec<Vec<AtomIdx>>,
) {
    let position = placed.len();
    if position == elements.len() {
        found.push(placed.clone());
        return;
    }
    for &atom in atoms {
        let fits = !placed.contains(&atom)
            && mol.atom(atom).element.atomic_number() == elements[position]
            && bonds.iter().all(|&(a, b)| {
                let other = match (a == position, b == position) {
                    (true, _) => b,
                    (_, true) => a,
                    _ => return true,
                };
                other >= position || mol.bond_between(atom, placed[other]).is_some()
            });
        if fits {
            placed.push(atom);
            extend(mol, atoms, elements, bonds, placed, found);
            placed.pop();
        }
    }
}

const STEMS: [&str; 10] = [
    "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec",
];

/// Benzene or a saturated carbocycle: one ring of carbons.
fn carbocycle(mol: &Molecule, atoms: &[AtomIdx]) -> Option<Ring> {
    let bonds = inner_bonds(mol, atoms);
    let all_carbon = atoms
        .iter()
        .all(|&a| mol.atom(a).element.atomic_number() == 6);
    if !all_carbon || bonds.len() != atoms.len() {
        return None;
    }
    let aromatic = chematic_perception::apply_aromaticity(mol);
    let benzene = atoms.len() == 6 && atoms.iter().all(|&a| aromatic.atom(a).aromatic);
    let saturated = bonds.iter().all(|&(_, _, o)| o == BondOrder::Single);
    if !benzene && !saturated {
        return None;
    }
    // Walk the ring both ways from every atom.
    let next = |from: AtomIdx, not: Option<AtomIdx>| {
        mol.neighbors(from)
            .map(|(n, _)| n)
            .find(|n| atoms.contains(n) && Some(*n) != not)
    };
    let mut numberings = Vec::new();
    for &start in atoms {
        let around: Vec<AtomIdx> = mol
            .neighbors(start)
            .map(|(n, _)| n)
            .filter(|n| atoms.contains(n))
            .collect();
        for &second in &around {
            let mut order = vec![start, second];
            while order.len() < atoms.len() {
                order.push(next(order[order.len() - 1], Some(order[order.len() - 2]))?);
            }
            numberings.push(order);
        }
    }
    let stem = if benzene {
        "benzen".to_string()
    } else {
        format!("cyclo{}an", STEMS.get(atoms.len().checked_sub(3)?)?)
    };
    Some(Ring {
        atoms: atoms.to_vec(),
        stem,
        e: true,
        numberings,
        numbered: atoms.len(),
        unsaturated_parent: false,
        benzene,
        carbocycle: true,
    })
}

/// Spell the ring system on `atoms`, if it is one that has a name here.
pub(super) fn ring(mol: &Molecule, atoms: &[AtomIdx]) -> Option<Ring> {
    if let Some(ring) = carbocycle(mol, atoms) {
        return Some(ring);
    }
    let table = SYSTEMS.iter().chain(TRIAZOLES.iter().map(|(_, s)| s));
    // Pyridine and piperidine have one skeleton: the bonds choose.
    let single = inner_bonds(mol, atoms)
        .iter()
        .all(|&(_, _, o)| o == BondOrder::Single);
    let mut fitting: Vec<&RingSystem> = table.collect();
    fitting.sort_by_key(|s| s.saturated != single);
    for system in fitting {
        let numberings = matches(mol, atoms, system);
        if numberings.is_empty() {
            continue;
        }
        let stem = match TRIAZOLES.iter().find(|(_, s)| s == system) {
            Some((locants, _)) => {
                let locants: Vec<String> = locants.iter().map(ToString::to_string).collect();
                format!("{}-{}", locants.join(","), system.stem)
            }
            None => system.stem.to_string(),
        };
        return Some(Ring {
            atoms: atoms.to_vec(),
            stem,
            e: system.e,
            numberings,
            numbered: system.numbered,
            unsaturated_parent: !system.saturated,
            benzene: false,
            carbocycle: false,
        });
    }
    None
}
