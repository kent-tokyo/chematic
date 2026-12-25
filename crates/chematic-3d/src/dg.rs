//! Rule-based 3D coordinate generation.
//!
//! This module implements a deterministic bond-angle-dihedral builder that
//! places heavy atoms in 3D space.  It is not a full distance-geometry solver;
//! it uses a DFS-based placement strategy with ideal bond lengths and ring
//! templates.
//!
//! Strategy:
//! 1. Find all connected components via BFS and process them independently.
//! 2. Within each component, detect rings using SSSR and place ring atoms on
//!    a regular polygon in the XY plane.
//! 3. Chain atoms are placed via DFS from a root, extending along directions
//!    chosen to approximate ideal bond angles and staggered dihedrals.
//! 4. Each component is offset along the X axis to avoid overlap.
//!
//! [`crate::dg_connectivity_ordered`] contains the connectivity-ordered
//! placement engine for issues #256/#255. The public `generate_coords` entry
//! point routes through that engine; the previous implementation is kept in
//! `dg_legacy_tests.rs` as a baseline for differential tests only.

use crate::fmath::DetMath;
use core::f64::consts::PI;
use std::collections::VecDeque;

use chematic_core::{AtomIdx, BondOrder, Molecule};
use chematic_perception::find_sssr;

use crate::coords::{Coords3D, Point3};

// ---------------------------------------------------------------------------
// Bond length lookup
// ---------------------------------------------------------------------------

/// Return the ideal bond length (angstroms) for the bond between atoms `a` and
/// `b` with the given bond order.
///
/// `pub(crate)`: also used by [`crate::dg_connectivity_ordered`].
pub(crate) fn ideal_bond_len(mol: &Molecule, a: AtomIdx, b: AtomIdx) -> f64 {
    let ea = mol.atom(a).element;
    let eb = mol.atom(b).element;

    // Retrieve the bond order between a and b.
    let order = mol
        .bond_between(a, b)
        .map(|(_, bond)| bond.order)
        .unwrap_or(BondOrder::Single);

    // Normalise element pair as (smaller_atomic_number, larger) for matching.
    let (lo, hi) = if ea.atomic_number() <= eb.atomic_number() {
        (ea.atomic_number(), eb.atomic_number())
    } else {
        (eb.atomic_number(), ea.atomic_number())
    };

    match (lo, hi, order) {
        // C–C
        (6, 6, BondOrder::Single) | (6, 6, BondOrder::Up) | (6, 6, BondOrder::Down) => 1.54,
        (6, 6, BondOrder::Double) => 1.34,
        (6, 6, BondOrder::Triple) => 1.20,
        (6, 6, BondOrder::Aromatic) => 1.40,
        // C–N
        (6, 7, BondOrder::Single) | (6, 7, BondOrder::Up) | (6, 7, BondOrder::Down) => 1.47,
        (6, 7, BondOrder::Double) => 1.27,
        (6, 7, BondOrder::Triple) => 1.16,
        (6, 7, BondOrder::Aromatic) => 1.34,
        // C–O
        (6, 8, BondOrder::Single) | (6, 8, BondOrder::Up) | (6, 8, BondOrder::Down) => 1.43,
        (6, 8, BondOrder::Double) => 1.22,
        (6, 8, BondOrder::Aromatic) => 1.36,
        // C–S
        (6, 16, _) => 1.82,
        // C–F
        (6, 9, _) => 1.35,
        // C–Cl
        (6, 17, _) => 1.77,
        // C–Br
        (6, 35, _) => 1.94,
        // C–I
        (6, 53, _) => 2.14,
        // C–H
        (1, 6, _) => 1.09,
        // N–H
        (1, 7, _) => 1.01,
        // O–H
        (1, 8, _) => 0.96,
        // Default
        _ => 1.54,
    }
}

// ---------------------------------------------------------------------------
// Hybridisation / ideal angle
// ---------------------------------------------------------------------------

/// Rough estimate of the ideal bond angle at atom `center`, based on its
/// degree and bond orders.  Returns the angle in radians.
///
/// `pub(crate)`: also used by [`crate::dg_connectivity_ordered`].
pub(crate) fn ideal_angle(mol: &Molecule, center: AtomIdx) -> f64 {
    let mut has_triple = false;
    let mut has_double_or_arom = false;

    for (_, bidx) in mol.neighbors(center) {
        match mol.bond(bidx).order {
            BondOrder::Triple => has_triple = true,
            BondOrder::Double | BondOrder::Aromatic => has_double_or_arom = true,
            _ => {}
        }
    }

    if has_triple {
        PI // 180°
    } else if has_double_or_arom || is_trigonal_boron(mol, center) {
        PI * 2.0 / 3.0 // 120°
    } else {
        109.5_f64.to_radians()
    }
}

/// Neutral boron with three neighbours (implicit hydrogens included): its
/// empty p orbital makes it trigonal planar even with single bonds only, as
/// RDKit's SP2 hybridization and UFF type `B_2` have it.
pub(crate) fn is_trigonal_boron(mol: &Molecule, idx: AtomIdx) -> bool {
    let atom = mol.atom(idx);
    atom.element.atomic_number() == 5
        && atom.charge == 0
        && mol.degree(idx) + usize::from(mol.implicit_hydrogen_count(idx)) == 3
}

/// Bonded positions and lone pairs `(bonded, lone_pairs)` around a main-group
/// centre of period 3 or below with five or six electron domains, which VSEPR
/// places on a trigonal bipyramid or an octahedron: SF₆, PCl₅, SF₄, ClF₃,
/// XeF₂, XeF₄, IF₅, SiF₆²⁻. A double or triple bond is one domain, and
/// implicit hydrogens count as bonded positions.
///
/// `None` for every other centre: one ideal angle then describes it.
pub(crate) fn expanded_octet_domains(mol: &Molecule, center: AtomIdx) -> Option<(usize, usize)> {
    let atom = mol.atom(center);
    let valence_electrons: i32 = match atom.element.atomic_number() {
        14 | 32 | 50 => 4,
        15 | 33 | 51 => 5,
        16 | 34 | 52 => 6,
        17 | 35 | 53 => 7,
        36 | 54 | 86 => 8,
        _ => return None,
    };
    if atom.aromatic {
        return None;
    }
    let hydrogens = mol.implicit_hydrogen_count(center);
    let mut bonding_electrons = i32::from(hydrogens);
    for (_, bidx) in mol.neighbors(center) {
        bonding_electrons += match mol.bond(bidx).order {
            BondOrder::Single | BondOrder::Up | BondOrder::Down => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => return None,
        };
    }
    let nonbonding = valence_electrons - i32::from(atom.charge) - bonding_electrons;
    if nonbonding < 0 || nonbonding % 2 != 0 {
        return None;
    }
    let bonded = mol.degree(center) + usize::from(hydrogens);
    let lone_pairs = (nonbonding / 2) as usize;
    matches!(bonded + lone_pairs, 5 | 6).then_some((bonded, lone_pairs))
}

/// Unit directions of the `bonded` positions of a trigonal bipyramid (five
/// domains) or an octahedron (six). Lone pairs take equatorial positions on
/// the bipyramid and stay trans to each other on the octahedron, so the
/// first direction is always bonded: seesaw SF₄, T-shaped ClF₃, linear XeF₂,
/// square pyramidal IF₅, square planar XeF₄.
pub(crate) fn expanded_octet_directions(bonded: usize, lone_pairs: usize) -> Vec<Point3> {
    let half_root3 = 3.0_f64.sqrt() / 2.0;
    let mut directions = if bonded + lone_pairs == 5 {
        // Axial pair first, then the equatorial positions.
        vec![
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, -1.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(-0.5, half_root3, 0.0),
            Point3::new(-0.5, -half_root3, 0.0),
        ]
    } else {
        // Trans pairs, the z pair last.
        vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, -1.0),
        ]
    };
    directions.truncate(bonded);
    directions
}

/// Assign explicit neighbours to distinct VSEPR sites by minimizing the
/// disagreement between all observed and template pair angles.
pub(crate) fn expanded_octet_angle_targets(
    mol: &Molecule,
    center: AtomIdx,
    coords: &Coords3D,
) -> Vec<(AtomIdx, AtomIdx, f64)> {
    let Some((bonded, lone_pairs)) = expanded_octet_domains(mol, center) else {
        return Vec::new();
    };
    let neighbors: Vec<_> = mol.neighbors(center).map(|(atom, _)| atom).collect();
    let directions = expanded_octet_directions(bonded, lone_pairs);
    if neighbors.len() > directions.len() {
        return Vec::new();
    }
    let origin = coords.get(center);
    let observed: Vec<_> = neighbors
        .iter()
        .map(|&atom| coords.get(atom).sub(&origin).normalize())
        .collect();
    let mut best = (f64::INFINITY, Vec::new());
    assign_expanded_sites(&observed, &directions, &mut Vec::new(), &mut best);
    if best.1.len() != neighbors.len() {
        return Vec::new();
    }
    let rings = find_sssr(mol);
    let mut targets = Vec::new();
    for i in 0..neighbors.len() {
        for j in i + 1..neighbors.len() {
            let ring_pair = rings.rings().iter().any(|ring| {
                ring.contains(&center)
                    && ring.contains(&neighbors[i])
                    && ring.contains(&neighbors[j])
                    && ring.iter().position(|&a| a == center).is_some_and(|c| {
                        let len = ring.len();
                        (ring[(c + 1) % len] == neighbors[i]
                            && ring[(c + len - 1) % len] == neighbors[j])
                            || (ring[(c + 1) % len] == neighbors[j]
                                && ring[(c + len - 1) % len] == neighbors[i])
                    })
            });
            let cosine = if ring_pair {
                observed[i].dot(&observed[j])
            } else {
                directions[best.1[i]].dot(&directions[best.1[j]])
            };
            targets.push((neighbors[i], neighbors[j], cosine.clamp(-1.0, 1.0).dacos()));
        }
    }
    targets
}

fn assign_expanded_sites(
    observed: &[Point3],
    directions: &[Point3],
    assigned: &mut Vec<usize>,
    best: &mut (f64, Vec<usize>),
) {
    let index = assigned.len();
    if index == observed.len() {
        let mut error = 0.0;
        for i in 0..index {
            for j in i + 1..index {
                let delta = observed[i].dot(&observed[j])
                    - directions[assigned[i]].dot(&directions[assigned[j]]);
                error += delta * delta;
            }
        }
        if error < best.0 {
            *best = (error, assigned.clone());
        }
        return;
    }
    for site in 0..directions.len() {
        if !assigned.contains(&site) {
            assigned.push(site);
            assign_expanded_sites(observed, directions, assigned, best);
            assigned.pop();
        }
    }
}

// ---------------------------------------------------------------------------
// Connected components
// ---------------------------------------------------------------------------

/// Return a list of connected components as atom-index lists.
///
/// `pub(crate)`: also used by [`crate::dg_connectivity_ordered`].
pub(crate) fn connected_components(mol: &Molecule) -> Vec<Vec<AtomIdx>> {
    let n = mol.atom_count();
    let mut visited = vec![false; n];
    let mut components: Vec<Vec<AtomIdx>> = Vec::new();

    for start in 0..n {
        if visited[start] {
            continue;
        }
        let mut component: Vec<AtomIdx> = Vec::new();
        let mut queue: VecDeque<AtomIdx> = VecDeque::new();
        let start_idx = AtomIdx(start as u32);
        visited[start] = true;
        queue.push_back(start_idx);

        while let Some(current) = queue.pop_front() {
            component.push(current);
            for (nb, _) in mol.neighbors(current) {
                if !visited[nb.0 as usize] {
                    visited[nb.0 as usize] = true;
                    queue.push_back(nb);
                }
            }
        }

        components.push(component);
    }

    components
}

// ---------------------------------------------------------------------------
// Main entry point
// ---------------------------------------------------------------------------

/// Generate 3D coordinates through the validated connectivity-ordered engine.
/// The output is non-degenerate and approximates ideal bond lengths, but is
/// not physically minimised. These are start coordinates: do not use them as a
/// structure. For a usable conformer, add hydrogens and call
/// [`crate::rdkit_embed::rdkit_embed_multiple_confs_mmff`].
pub fn generate_coords(mol: &Molecule) -> Coords3D {
    crate::dg_connectivity_ordered::generate_coords_connectivity_ordered(mol)
}

// ---------------------------------------------------------------------------
// Vector math helpers
// ---------------------------------------------------------------------------

/// Return any unit vector perpendicular to `v`.
///
/// `pub(crate)`: also used by [`crate::dg_connectivity_ordered`].
pub(crate) fn perpendicular_to(v: Point3) -> Point3 {
    // Choose a candidate that is not parallel to v.
    let candidate = if v.x.abs() < 0.9 {
        Point3::new(1.0, 0.0, 0.0)
    } else {
        Point3::new(0.0, 1.0, 0.0)
    };
    // Gram-Schmidt: subtract projection of candidate onto v.
    let proj = v.scale(v.dot(&candidate));
    candidate.sub(&proj).normalize()
}

/// Rotate vector `v` around unit axis `axis` by angle `theta` (radians).
///
/// Uses Rodrigues' rotation formula:
///   v' = v*cos(theta) + (axis × v)*sin(theta) + axis*(axis·v)*(1 - cos(theta))
///
/// `pub(crate)`: also used by [`crate::dg_connectivity_ordered`].
pub(crate) fn rotate_around_axis(v: Point3, axis: Point3, theta: f64) -> Point3 {
    let cos_t = theta.dcos();
    let sin_t = theta.dsin();
    let dot = axis.dot(&v);

    // v*cos + (axis × v)*sin + axis*(dot)*(1 - cos)
    let term1 = v.scale(cos_t);
    let term2 = axis.cross(&v).scale(sin_t);
    let term3 = axis.scale(dot * (1.0 - cos_t));
    term1.add(&term2).add(&term3)
}

#[cfg(test)]
#[path = "dg_legacy_tests.rs"]
mod legacy;
#[cfg(test)]
pub(crate) use legacy::generate_coords_legacy;

#[cfg(test)]
#[path = "dg_tests.rs"]
mod tests;
