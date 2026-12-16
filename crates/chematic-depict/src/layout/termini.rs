//! Place a two-bond side chain at a saturated ring atom.
use super::{
    AtomIdx, BOND_LEN, HashMap, Molecule, Point, cages::segment_distance, segments_intersect,
};
use crate::fmath::DetMath;
use chematic_core::BondOrder;
use std::f64::consts::FRAC_PI_6;

const BOND_CLEARANCE: f64 = 0.25 * BOND_LEN;

pub(super) fn clear_terminal_bend(
    mol: &Molecule,
    tip: AtomIdx,
    bend: AtomIdx,
    ring_systems: &HashMap<AtomIdx, usize>,
    placed: &mut [Option<Point>],
) {
    if mol.degree(tip) != 1 || mol.degree(bend) != 2 || ring_systems.contains_key(&bend) {
        return;
    }
    let Some((root, _)) = mol.neighbors(bend).find(|&(atom, _)| atom != tip) else {
        return;
    };
    if !ring_systems.contains_key(&root)
        || mol
            .neighbors(root)
            .chain(mol.neighbors(bend))
            .any(|(_, bond)| mol.bond(bond).order != BondOrder::Single)
    {
        return;
    }
    let [Some(a), Some(b), Some(c)] = [root, bend, tip].map(|i| placed[i.0 as usize]) else {
        return;
    };
    let stationary_bonds = || {
        mol.bonds().filter_map(|(_, bond)| {
            let (u, v) = (bond.atom1, bond.atom2);
            // Every bond of the two-atom branch touches the bend.
            if u == bend || v == bend {
                return None;
            }
            let (p, q) = (placed[u.0 as usize]?, placed[v.0 as usize]?);
            Some(if v == root {
                (true, q, p)
            } else {
                (u == root, p, q)
            })
        })
    };
    // The usual atom-to-atom clearance misses a tip near the middle of
    // a ring bond when both endpoints are far enough away.
    if !stationary_bonds().any(|(_, p, q)| segment_distance(c, p, q) < BOND_CLEARANCE) {
        return;
    }
    // Turn the two bonds together to preserve the angle at the bend.
    for angle in [FRAC_PI_6, -FRAC_PI_6] {
        let (sin, cos) = angle.dsin_cos();
        let rotate = |p: Point| {
            let (x, y) = (p.x - a.x, p.y - a.y);
            Point::new(a.x + x * cos - y * sin, a.y + x * sin + y * cos)
        };
        let (new_b, new_c) = (rotate(b), rotate(c));
        let close_atom = placed.iter().enumerate().any(|(i, point)| {
            i != tip.0 as usize
                && i != bend.0 as usize
                && point.is_some_and(|p| {
                    new_b.dist(&p) < 0.5 * BOND_LEN || new_c.dist(&p) < 0.5 * BOND_LEN
                })
        });
        if close_atom {
            continue;
        }
        let clear = stationary_bonds().all(|(at_root, p, q)| {
            let first_clear = if at_root {
                // Both bonds start at a. Preserve their order around that atom.
                !segments_intersect(b, new_b, a, q)
                    && segment_distance(q, a, new_b) >= BOND_CLEARANCE
                    && segment_distance(new_b, a, q) >= BOND_CLEARANCE
            } else {
                bonds_clear(a, new_b, p, q)
            };
            first_clear && bonds_clear(new_b, new_c, p, q)
        });
        if clear {
            placed[bend.0 as usize] = Some(new_b);
            placed[tip.0 as usize] = Some(new_c);
            return;
        }
    }
}

/// Clearance between two bonds with distinct endpoints.
fn bonds_clear(a: Point, b: Point, p: Point, q: Point) -> bool {
    !segments_intersect(a, b, p, q)
        && segment_distance(a, p, q) >= BOND_CLEARANCE
        && segment_distance(b, p, q) >= BOND_CLEARANCE
        && segment_distance(p, a, b) >= BOND_CLEARANCE
        && segment_distance(q, a, b) >= BOND_CLEARANCE
}
