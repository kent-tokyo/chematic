//! Which bonds may be multiple when a structure has no hydrogen atoms: the
//! heavy-atom geometry is then the only evidence, so ring planarity, the
//! planarity of three-coordinate atoms and bond lengths are all used.

use std::collections::{HashSet, VecDeque};

use chematic_core::Element;

use super::angle;
use crate::vector3::distance;

/// Mean absolute ring torsion (degrees) below which a ring counts as planar.
const PLANAR_RING: f64 = 18.0;
/// Angle sum (degrees) at or above which a three-coordinate atom is flat.
const FLAT_ATOM: f64 = 345.0;
/// Longest multiple bond outside a planar ring, over the covalent radius sum.
const LONGEST_MULTIPLE: f64 = 0.92;
/// Longest C=O (or C=S) read from its length alone.
const CARBONYL: f64 = 0.91;
/// Longest multiple bond inside a planar ring.
const LONGEST_RING_MULTIPLE: f64 = 0.975;
/// Largest ring examined.
const MAX_RING: usize = 7;

/// Extra bond orders each atom can take, and the matching length ratio of
/// each bond (infinite: never multiple).
pub(super) struct Capacity {
    pub(super) extra: Vec<i32>,
    pub(super) ratio: Vec<f64>,
    /// Bonds that are double whatever the matching says: a short C=O or C=S.
    pub(super) fixed: Vec<usize>,
}

pub(super) fn capacity(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    neighbors: &[Vec<usize>],
    edges: &[(usize, usize)],
    ratio: &[f64],
) -> Capacity {
    let n = elements.len();
    let mut planar_edge = HashSet::new();
    let mut planar_atom = vec![false; n];
    for &(a, b) in edges {
        let Some(ring) = smallest_ring(neighbors, a, b) else {
            continue;
        };
        if ring_torsion(positions, &ring) < PLANAR_RING {
            planar_edge.insert((a, b));
            for &i in &ring {
                planar_atom[i] = true;
            }
        }
    }
    let carbonyl = short_carbonyls(elements, neighbors, edges, ratio);
    let extra = (0..n)
        .map(|i| {
            if carbonyl[i].is_some() {
                1
            } else {
                atom_extra(elements, positions, neighbors, &planar_atom, i)
            }
        })
        .collect();
    let ratio = edges
        .iter()
        .zip(ratio)
        .map(|(&(a, b), &r)| {
            let planar = planar_edge.contains(&(a, b));
            bond_ratio(elements, neighbors, &planar_atom, (a, b), planar, r)
        })
        .collect();
    let fixed = carbonyl.iter().flatten().map(|&(_, k)| k).collect();
    Capacity {
        extra,
        ratio,
        fixed,
    }
}

/// The shortest terminal O or S on each carbon, if it is short enough: its
/// length ratio and bond index.
fn short_carbonyls(
    elements: &[Option<Element>],
    neighbors: &[Vec<usize>],
    edges: &[(usize, usize)],
    ratio: &[f64],
) -> Vec<Option<(f64, usize)>> {
    let z = |i: usize| elements[i].map_or(0, Element::atomic_number);
    let mut carbonyl: Vec<Option<(f64, usize)>> = vec![None; elements.len()];
    for (k, (&(a, b), &r)) in edges.iter().zip(ratio).enumerate() {
        for (c, o) in [(a, b), (b, a)] {
            if z(c) == 6
                && matches!(z(o), 8 | 16)
                && neighbors[o].len() == 1
                && r < CARBONYL
                && carbonyl[c].is_none_or(|(best, _)| r < best)
            {
                carbonyl[c] = Some((r, k));
            }
        }
    }
    carbonyl
}

/// Extra bond orders the geometry around atom `i` allows.
fn atom_extra(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    neighbors: &[Vec<usize>],
    planar_atom: &[bool],
    i: usize,
) -> i32 {
    let z = |i: usize| elements[i].map_or(0, Element::atomic_number);
    let list = &neighbors[i];
    match list.len() {
        0 => 0,
        1 => {
            let r = ratio_to(elements, positions, i, list[0]);
            if r < 0.84 {
                2
            } else if r < 0.93 {
                1
            } else {
                0
            }
        }
        2 => {
            let a = angle(&positions[list[0]], &positions[i], &positions[list[1]]);
            if a > 155.0 {
                2
            } else {
                i32::from(planar_atom[i] || a > 115.0)
            }
        }
        3 => {
            let p = |k: usize| &positions[list[k]];
            let sum = angle(p(0), &positions[i], p(1))
                + angle(p(1), &positions[i], p(2))
                + angle(p(0), &positions[i], p(2));
            // Sulfonyl and phosphoryl centres take their double
            // bonds through their terminal atoms.
            i32::from(sum >= FLAT_ATOM || matches!(z(i), 15 | 16))
        }
        _ => i32::from(matches!(z(i), 15 | 16 | 17 | 33 | 34 | 35 | 52 | 53)) * 2,
    }
}

/// The matching length ratio of the bond `a`-`b` (infinite: never multiple).
fn bond_ratio(
    elements: &[Option<Element>],
    neighbors: &[Vec<usize>],
    planar_atom: &[bool],
    (a, b): (usize, usize),
    planar: bool,
    r: f64,
) -> f64 {
    let z = |i: usize| elements[i].map_or(0, Element::atomic_number);
    let hypervalent = [a, b].iter().any(|&i| matches!(z(i), 15 | 16 | 33 | 34));
    if planar {
        if r <= LONGEST_RING_MULTIPLE {
            r.min(0.92)
        } else {
            f64::INFINITY
        }
    } else if r > LONGEST_MULTIPLE && !hypervalent {
        f64::INFINITY
    } else {
        // An NH or NH2 beside a flat ring donates its lone pair:
        // every other partner comes first.
        let donor = |n: usize, c: usize| {
            z(n) == 7 && neighbors[n].len() < 3 && planar_atom[c] && !planar_atom[n]
        };
        if donor(a, b) || donor(b, a) {
            r.max(0.99)
        } else {
            r
        }
    }
}

fn ratio_to(elements: &[Option<Element>], positions: &[[f64; 3]], i: usize, j: usize) -> f64 {
    match (elements[i], elements[j]) {
        (Some(a), Some(b)) => {
            distance(&positions[i], &positions[j])
                / (a.covalent_radius() as f64 + b.covalent_radius() as f64)
        }
        _ => 1.0,
    }
}

/// The atoms of the smallest ring through the bond `a`-`b`, in ring order.
fn smallest_ring(neighbors: &[Vec<usize>], a: usize, b: usize) -> Option<Vec<usize>> {
    let mut parent = std::collections::HashMap::from([(a, a)]);
    let mut queue = VecDeque::from([(a, 1usize)]);
    while let Some((v, depth)) = queue.pop_front() {
        if depth >= MAX_RING {
            continue;
        }
        for &w in &neighbors[v] {
            if (v == a && w == b) || parent.contains_key(&w) {
                continue;
            }
            parent.insert(w, v);
            if w == b {
                let mut ring = vec![b];
                let mut at = b;
                while at != a {
                    at = parent[&at];
                    ring.push(at);
                }
                return Some(ring);
            }
            queue.push_back((w, depth + 1));
        }
    }
    None
}

/// Mean absolute torsion angle (degrees) around a ring.
fn ring_torsion(positions: &[[f64; 3]], ring: &[usize]) -> f64 {
    let n = ring.len();
    // Three- and four-membered rings are flat without being unsaturated.
    if n < 5 {
        return 180.0;
    }
    let sub = |a: usize, b: usize| {
        let (p, q) = (positions[ring[a % n]], positions[ring[b % n]]);
        [p[0] - q[0], p[1] - q[1], p[2] - q[2]]
    };
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let total: f64 = (0..n)
        .map(|i| {
            let (b1, b2, b3) = (sub(i + 1, i), sub(i + 2, i + 1), sub(i + 3, i + 2));
            let (p, q) = (cross(b1, b2), cross(b2, b3));
            let x = dot(p, q);
            let y = dot(cross(p, q), b2) / dot(b2, b2).sqrt().max(f64::MIN_POSITIVE);
            y.atan2(x).to_degrees().abs()
        })
        .sum();
    total / n as f64
}
