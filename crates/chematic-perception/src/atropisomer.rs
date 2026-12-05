//! RDKit's atropisomer perception (`Atropisomers::detectAtropisomerChirality`,
//! RDKit 2026.09.3): a wedge or hash bond starting at one end of a single
//! bond between two sp2 atoms fixes the bond's axial configuration.
//!
//! The caller supplies the wedges (bond, its starting atom, wedge or hash),
//! RDKit's sp2 flags and, when there is one, the conformer. Without a
//! conformer (CXSMILES without coordinates) the wedges alone decide, as in
//! RDKit's no-conformer branch.

use chematic_core::{AtomIdx, Atropisomer, BondIdx, BondOrder, Molecule, Point3};
use rustc_hash::FxHashSet;
use std::collections::{BTreeSet, HashMap};

/// A wedge (`BEGINWEDGE`) or a hash (`BEGINDASH`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Wedge {
    /// Solid wedge: the far end points towards the viewer.
    Up,
    /// Hashed wedge: the far end points away.
    Down,
}

/// The coordinates RDKit perceives an atropisomer with.
#[derive(Debug, Clone, Copy)]
pub enum AtropFrame<'a> {
    /// No conformer: wedges alone.
    NoCoordinates,
    /// A 2D drawing (z ignored); wedges lift the substituents.
    TwoD(&'a [Point3]),
    /// A 3D conformer: the wedges only nominate bonds.
    ThreeD(&'a [Point3]),
}

const REALLY_SMALL: f64 = 1e-7;

/// RDKit's SINGLE bond: a single (or wedge-marked) bond that RDKit's
/// aromaticity does not claim (a Kekulé ring bond of an aromatic ring is
/// AROMATIC there), or a bond between aromatic atoms outside any ring (a
/// biaryl bond written without `-`).
fn rdkit_single(
    mol: &Molecule,
    bond: BondIdx,
    ring_bonds: &[bool],
    aromatic: &FxHashSet<BondIdx>,
) -> bool {
    if aromatic.contains(&bond) {
        return false;
    }
    match mol.bond(bond).order {
        BondOrder::Single | BondOrder::Up | BondOrder::Down => true,
        BondOrder::Aromatic => !ring_bonds[bond.0 as usize],
        _ => false,
    }
}

/// `getAtropisomerAtomsAndBonds` for one end: its other bonds, the one to the
/// lower-numbered neighbour first.
fn end_bonds(mol: &Molecule, end: AtomIdx, axis: BondIdx) -> Vec<(AtomIdx, BondIdx)> {
    let mut out: Vec<(AtomIdx, BondIdx)> = mol.neighbors(end).filter(|&(_, b)| b != axis).collect();
    if out.len() == 2 && out[1].0.0 < out[0].0.0 {
        out.swap(0, 1);
    }
    out
}

/// `getBondDir`: the wedge this end implies for its first bond; `None` when
/// both bonds carry the same wedge (RDKit gives up).
fn end_dir(
    others: &[(AtomIdx, BondIdx)],
    wedges: &HashMap<BondIdx, (AtomIdx, Wedge)>,
) -> Option<Option<Wedge>> {
    let dir = |slot: usize| {
        others
            .get(slot)
            .and_then(|(_, b)| wedges.get(b))
            .map(|w| w.1)
    };
    let (first, second) = (dir(0), dir(1));
    if first.is_some() && first == second {
        return None;
    }
    Some(match (first, second) {
        (Some(Wedge::Up), _) | (_, Some(Wedge::Down)) => Some(Wedge::Up),
        (Some(Wedge::Down), _) | (_, Some(Wedge::Up)) => Some(Wedge::Down),
        _ => None,
    })
}

fn project(v: Point3, y: Point3, z: Point3) -> Point3 {
    Point3::new(0.0, v.dot(&y), v.dot(&z))
}

/// `getAtropIsomerEndVect` (2D) and the matching 3D projection: the first
/// neighbour's direction in the plane across the bond, or the opposite of
/// the second's when the first is collinear with the bond.
fn end_vector(
    positions: &[Point3],
    end: AtomIdx,
    others: &[(AtomIdx, BondIdx)],
    y: Point3,
    z: Point3,
) -> Option<Point3> {
    let at = |a: AtomIdx| positions.get(a.0 as usize).copied();
    let origin = at(end)?;
    let mut v = project(at(others[0].0)?.sub(&origin), y, z);
    if let Some(&(second, _)) = others.get(1) {
        let w = project(at(second)?.sub(&origin), y, z);
        if v.norm() < REALLY_SMALL {
            v = w.scale(-1.0);
        } else if v.dot(&w) > REALLY_SMALL {
            return None;
        }
    }
    (v.norm() >= REALLY_SMALL).then(|| v.normalize())
}

/// `DetectAtropisomerChiralityOneBond`: `Some(clockwise)` for the bond's
/// references (the lower-numbered neighbour of each end).
fn detect_one(
    ends: [(AtomIdx, Vec<(AtomIdx, BondIdx)>); 2],
    wedges: &HashMap<BondIdx, (AtomIdx, Wedge)>,
    frame: AtropFrame<'_>,
) -> Option<bool> {
    let positions = match frame {
        AtropFrame::NoCoordinates => {
            let first = end_dir(&ends[0].1, wedges)?;
            let second = end_dir(&ends[1].1, wedges)?;
            if first == second {
                return None;
            }
            return match (first, second) {
                (Some(Wedge::Up), _) | (_, Some(Wedge::Down)) => Some(false),
                (Some(Wedge::Down), _) | (_, Some(Wedge::Up)) => Some(true),
                _ => None,
            };
        }
        AtropFrame::TwoD(p) | AtropFrame::ThreeD(p) => p,
    };
    let begin = positions.get(ends[0].0.0 as usize).copied()?;
    let finish = positions.get(ends[1].0.0 as usize).copied()?;
    let x = finish.sub(&begin);
    if x.norm() < REALLY_SMALL {
        return None;
    }
    let x = x.normalize();
    let (y, z) = match frame {
        AtropFrame::TwoD(_) => (
            Point3::new(-x.y, x.x, 0.0).normalize(),
            Point3::new(0.0, 0.0, 1.0),
        ),
        _ => {
            let seed = if x.x.abs() > REALLY_SMALL || x.y.abs() > REALLY_SMALL {
                Point3::new(0.0, 0.0, 1.0)
            } else {
                Point3::new(1.0, 0.0, 0.0)
            };
            let y = seed.cross(&x);
            let z = x.cross(&y);
            (y.normalize(), z.normalize())
        }
    };
    let mut vectors = [Point3::new(0.0, 0.0, 0.0); 2];
    for (slot, (end, others)) in ends.iter().enumerate() {
        if let AtropFrame::TwoD(_) = frame {
            // A 2D drawing: a wedge lifts this end's first neighbour out of
            // the plane.
            let dir = end_dir(others, wedges)?;
            let mut v = end_vector(positions, *end, others, y, z)?;
            match dir {
                Some(Wedge::Up) => {
                    v.y *= 0.707;
                    v.z = v.y.abs();
                }
                Some(Wedge::Down) => {
                    v.y *= 0.707;
                    v.z = -v.y.abs();
                }
                None => {}
            }
            vectors[slot] = v;
        } else {
            vectors[slot] = end_vector(positions, *end, others, y, z)?;
        }
    }
    let cross = vectors[1].cross(&vectors[0]);
    if cross.x > REALLY_SMALL {
        Some(false)
    } else if cross.x < -REALLY_SMALL {
        Some(true)
    } else {
        None
    }
}

/// Whether `bond` lies on a ring of fewer than 8 atoms, where RDKit's
/// stereo perception drops an atropisomer again
/// (`minRingSizeForDoubleBondStereo`).
fn in_small_ring(mol: &Molecule, bond: BondIdx) -> bool {
    let entry = mol.bond(bond);
    let mut dist = vec![usize::MAX; mol.atom_count()];
    let mut queue = std::collections::VecDeque::from([entry.atom1]);
    dist[entry.atom1.0 as usize] = 0;
    while let Some(atom) = queue.pop_front() {
        let d = dist[atom.0 as usize];
        if d + 1 >= 7 {
            continue;
        }
        for (next, via) in mol.neighbors(atom) {
            if via != bond && dist[next.0 as usize] == usize::MAX {
                dist[next.0 as usize] = d + 1;
                if next == entry.atom2 {
                    return true;
                }
                queue.push_back(next);
            }
        }
    }
    false
}

/// RDKit's `detectAtropisomerChirality` for a molecule read with wedges:
/// every single bond next to the starting atom of a wedge or hash, between
/// two sp2 atoms of total degree 2 or 3 (`sp2[i]`), whose wedges and
/// coordinates fix an axial configuration.
pub fn detect_atropisomers(
    mol: &Molecule,
    wedges: &HashMap<BondIdx, (AtomIdx, Wedge)>,
    sp2: &[bool],
    frame: AtropFrame<'_>,
) -> Vec<(BondIdx, Atropisomer)> {
    if wedges.is_empty() {
        return Vec::new();
    }
    let ring_bonds = crate::ring_bond_flags(mol);
    let mut candidates = BTreeSet::new();
    for (&wedged, &(start, _)) in wedges {
        if !matches!(
            mol.bond(wedged).order,
            BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Aromatic
        ) {
            continue;
        }
        for (_, bond) in mol.neighbors(start) {
            if bond != wedged {
                candidates.insert(bond);
            }
        }
    }
    if candidates.is_empty() {
        return Vec::new();
    }
    let (_, aromatic) = crate::rdkit_parity::rdkit_parity_aromaticity(mol);
    let total_degree = |a: AtomIdx| mol.degree(a) + chematic_core::implicit_hcount(mol, a) as usize;
    let mut out = Vec::new();
    for axis in candidates {
        let bond = mol.bond(axis);
        // A wedge drawn on the axis itself starts at its begin atom, so a
        // CXSMILES wedge from `atom2` reverses the bond (as RDKit's parser
        // does), and with it the ends.
        let (a, b) = match wedges.get(&axis) {
            Some(&(start, _)) if start == bond.atom2 => (bond.atom2, bond.atom1),
            _ => (bond.atom1, bond.atom2),
        };
        if !rdkit_single(mol, axis, &ring_bonds, &aromatic)
            || mol.bond_stereo_is_unspecified(axis)
            || (ring_bonds[axis.0 as usize] && in_small_ring(mol, axis))
            || ![a, b].iter().all(|&e| {
                (2..=3).contains(&total_degree(e)) && sp2.get(e.0 as usize) == Some(&true)
            })
        {
            continue;
        }
        let ends = [(a, end_bonds(mol, a, axis)), (b, end_bonds(mol, b, axis))];
        if ends
            .iter()
            .any(|(_, others)| others.is_empty() || others.len() > 2)
        {
            continue;
        }
        let references = [ends[0].1[0].0, ends[1].1[0].0];
        if let Some(clockwise) = detect_one(ends, wedges, frame) {
            out.push((
                axis,
                Atropisomer {
                    references,
                    clockwise,
                },
            ));
        }
    }
    out
}

#[cfg(test)]
#[path = "atropisomer_tests.rs"]
mod tests;
