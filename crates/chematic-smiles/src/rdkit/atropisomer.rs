//! Atropisomers in RDKit's model: the `STEREOATROPCW`/`CCW` tags a
//! chematic molecule carries, and the `wU`/`wD` wedges RDKit 2026.09.3's
//! `MolToCXSmiles` writes for them without a conformer
//! (`Atropisomers::WedgeBondFromAtropisomerOneBondNoConf` and the
//! atropisomer part of `get_bond_config_block`).

use std::collections::BTreeMap;

use chematic_core::{AtomIdx, Molecule};

use super::mol::{BondType, Mol};

/// Tag `m` (built from `mol`, `kept[i]` the chematic atom of RDKit atom `i`)
/// with `mol`'s atropisomers. A reference RDKit removed (a hydrogen) moves
/// to the other neighbour of its end; the tag is then taken from the
/// lowest-numbered other neighbour of each end, as RDKit stores it.
pub(super) fn tag_atropisomers(m: &mut Mol, mol: &Molecule, kept: &[usize]) {
    m.atropisomers.clear();
    m.atropisomer_begins.clear();
    if !mol.has_atropisomers() {
        return;
    }
    let mut to_rd = vec![None; mol.atom_count()];
    for (rd, &ch) in kept.iter().enumerate() {
        to_rd[ch] = Some(rd);
    }
    let rd = |a: AtomIdx| to_rd.get(a.0 as usize).copied().flatten();
    for (bond, atrop) in mol.atropisomers() {
        let entry = mol.bond(bond);
        let (Some(b0), Some(b1)) = (rd(entry.atom1), rd(entry.atom2)) else {
            continue;
        };
        let Some(rd_bond) = m.atom_bonds[b0]
            .iter()
            .copied()
            .find(|&b| m.bonds[b].other(b0) == b1)
        else {
            continue;
        };
        let mut clockwise = atrop.clockwise;
        let mut ok = true;
        let mut begin = None;
        for reference in atrop.references {
            // The end this reference hangs on, and its RDKit atom.
            let Some(end) = [entry.atom1, entry.atom2]
                .into_iter()
                .find(|&e| mol.neighbors(e).any(|(n, b)| n == reference && b != bond))
            else {
                ok = false;
                break;
            };
            let end_rd = rd(end).unwrap_or(usize::MAX);
            begin.get_or_insert(end_rd);
            let others: Vec<usize> = m.atom_bonds[end_rd]
                .iter()
                .filter(|&&b| b != rd_bond)
                .map(|&b| m.bonds[b].other(end_rd))
                .collect();
            let Some(&lowest) = others.iter().min() else {
                ok = false;
                break;
            };
            // A removed reference stands for the other neighbour, mirrored.
            let reference_rd = match rd(reference) {
                Some(r) => r,
                None => {
                    clockwise = !clockwise;
                    match others.iter().find(|&&o| Some(o) != rd(reference)) {
                        Some(&o) if others.len() == 1 => o,
                        _ => {
                            ok = false;
                            break;
                        }
                    }
                }
            };
            if reference_rd != lowest {
                clockwise = !clockwise;
            }
        }
        if ok {
            m.atropisomers.push((rd_bond, clockwise));
            if let Some(begin) = begin {
                m.atropisomer_begins.push((rd_bond, begin));
            }
        }
    }
    m.atropisomers.sort_unstable();
}

/// `getAtropisomerAtomsAndBonds` for one end: its other bonds, the one to
/// the lower-numbered neighbour first.
fn end_bonds(m: &Mol, end: usize, axis: usize) -> Vec<usize> {
    let mut out: Vec<usize> = m.atom_bonds[end]
        .iter()
        .copied()
        .filter(|&b| b != axis)
        .collect();
    if out.len() == 2 && m.bonds[out[1]].other(end) < m.bonds[out[0]].other(end) {
        out.swap(0, 1);
    }
    out
}

/// A wedge picked for an atropisomer: its start atom and whether it is a
/// wedge (`true`, `BEGINWEDGE`) or a hash.
#[derive(Clone, Copy)]
struct Wedge {
    start: usize,
    up: bool,
}

/// `wedgeBondsFromAtropisomers(mol, nullptr, wedgeBonds)` after
/// `pickBondsToWedge`'s chiral-centre picks.
fn atropisomer_wedges(m: &Mol, orient: &mut [(usize, usize)]) -> BTreeMap<usize, Wedge> {
    let mut taken: std::collections::BTreeSet<usize> = super::molblock2d::pick_bonds_to_wedge(m)
        .into_keys()
        .collect();
    let mut wedges: BTreeMap<usize, Wedge> = BTreeMap::new();
    for &(axis, clockwise) in &m.atropisomers {
        let degree_ok = |a: usize| (2..=3).contains(&m.total_degree(a));
        let ends = [orient[axis].0, orient[axis].1];
        if m.bonds[axis].bt != BondType::Single || !degree_ok(ends[0]) || !degree_ok(ends[1]) {
            continue;
        }
        let others = [end_bonds(m, ends[0], axis), end_bonds(m, ends[1], axis)];
        if others.iter().any(Vec::is_empty) {
            continue;
        }
        // A wedge already starting at either end (another axis picked it)
        // is reused, its direction set for this axis.
        let mut reused = false;
        for (which_end, list) in others.iter().enumerate() {
            for (which_bond, &b) in list.iter().enumerate() {
                if let Some(w) = wedges.get_mut(&b)
                    && w.start == ends[which_end]
                {
                    w.up = (usize::from(clockwise) + which_bond + which_end) % 2 == 0;
                    reused = true;
                }
            }
        }
        if reused {
            continue;
        }
        // (end, slot, ring count, single, wedge)
        let mut best: Option<(usize, usize, usize, bool, bool)> = None;
        for (which_end, list) in others.iter().enumerate() {
            for (which_bond, &b) in list.iter().enumerate() {
                let cand = &m.bonds[b];
                if !matches!(cand.bt, BondType::Single | BondType::Aromatic) || taken.contains(&b) {
                    continue;
                }
                let rings = m.num_bond_rings(b);
                let single = cand.bt == BondType::Single;
                let up = (usize::from(clockwise) + which_bond + which_end) % 2 == 0;
                let better = match best {
                    None => true,
                    Some((_, _, best_rings, best_single, best_up)) => {
                        if rings != best_rings {
                            rings < best_rings
                        } else if best_single != single {
                            single
                        } else {
                            !best_up && up
                        }
                    }
                };
                if better {
                    best = Some((which_end, which_bond, rings, single, up));
                }
            }
        }
        if let Some((which_end, which_bond, ..)) = best {
            let b = others[which_end][which_bond];
            taken.insert(b);
            // The wedge starts at its begin atom: `setBeginAtom` reverses it.
            orient[b] = (ends[which_end], m.bonds[b].other(ends[which_end]));
            wedges.insert(
                b,
                Wedge {
                    start: ends[which_end],
                    up: (usize::from(clockwise) + which_bond + which_end) % 2 == 0,
                },
            );
        }
    }
    wedges
}

/// The `wD:`/`wU:` part of `get_bond_config_block` without coordinates:
/// each atropisomer wedge as `start.bond` in output order, flipped when the
/// SMILES order swaps the axis or the far end's neighbours.
pub(super) fn atropisomer_wedge_block(m: &Mol, atoms: &[usize], bonds: &[usize]) -> String {
    if m.atropisomers.is_empty() {
        return String::new();
    }
    let mut orient: Vec<(usize, usize)> = m.bonds.iter().map(|b| (b.begin, b.end)).collect();
    for &(axis, begin) in &m.atropisomer_begins {
        orient[axis] = (begin, m.bonds[axis].other(begin));
    }
    let wedges = atropisomer_wedges(m, &mut orient);
    let pos = |a: usize| atoms.iter().position(|&x| x == a).unwrap_or(atoms.len());
    let mut down = Vec::new();
    let mut up = Vec::new();
    for (i, &b) in bonds.iter().enumerate() {
        let Some(wedge) = wedges.get(&b) else {
            continue;
        };
        let first = wedge.start;
        let Some(&axis) = m.atom_bonds[first]
            .iter()
            .find(|&&nb| nb != b && m.atropisomers.iter().any(|&(x, _)| x == nb))
        else {
            continue;
        };
        let (begin, end_atom) = orient[axis];
        let mut swaps = usize::from(pos(begin) > pos(end_atom));
        for end in [begin, end_atom] {
            if end == first {
                continue;
            }
            let list = end_bonds(m, end, axis);
            if list.len() == 2
                && pos(m.bonds[list[0]].other(end)) > pos(m.bonds[list[1]].other(end))
            {
                swaps += 1;
            }
        }
        let entry = format!("{}.{i}", pos(first));
        if wedge.up == (swaps % 2 == 0) {
            up.push(entry);
        } else {
            down.push(entry);
        }
    }
    let mut parts = Vec::new();
    if !down.is_empty() {
        parts.push(format!("wD:{}", down.join(",")));
    }
    if !up.is_empty() {
        parts.push(format!("wU:{}", up.join(",")));
    }
    parts.join(",")
}

#[cfg(test)]
#[path = "atropisomer_tests.rs"]
mod tests;
