//! Fixed drawings for small bridged ring systems that neither the polygon
//! placement nor stress majorization nor a Schlegel drawing draws cleanly.
//!
//! A template is the ring-system graph, as a list of bonds, together with
//! one coordinate per atom in bond lengths. [`template_cage`] looks for a
//! graph isomorphism between the template and the ring system being drawn,
//! tries every such mapping and its mirror image, and keeps the one that
//! leaves the substituents the most room, then lies closest to the current
//! drawing.
//!
//! The coordinates are original. Each was obtained by minimising, from
//! starting points of the system's graph (a planar Tutte embedding of one
//! face, or classical multidimensional scaling of the graph distances
//! followed by stress majorization), the sum of the squared bond-length
//! errors plus a hinge penalty that keeps non-bonded atoms at least 0.6 bond
//! lengths apart and every atom at least 0.35 bond lengths from every bond it
//! is not on. They were then centred, turned onto their principal axes,
//! scaled so that the median bond is one bond length and rounded to four
//! decimals; the figures quoted with each template are for the rounded
//! values.

use super::*;

/// One template: the bonds of the ring-system graph (atom numbers are the
/// template's own) and the position of each atom in bond lengths.
struct CageTemplate {
    bonds: &'static [(usize, usize)],
    xy: &'static [(f64, f64)],
}

/// Bicyclo[1.1.1]pentane: bridgeheads 1 and 3, bridges 0, 2 and 4. The
/// middle bridge sits on the line between the bridgeheads, the other two
/// above and below it. Bonds 0.832 and 1.0 bond lengths (worst deviation
/// from the median 0.168), nearest non-bonded pair 0.555, nearest atom to a
/// bond it is not on 0.462, no crossing.
const BICYCLO_111_PENTANE: CageTemplate = CageTemplate {
    bonds: &[(0, 1), (0, 3), (1, 2), (1, 4), (2, 3), (3, 4)],
    xy: &[
        (0.0, 0.5547),
        (-0.8321, 0.0),
        (0.0, 0.0),
        (0.8321, 0.0),
        (0.0, -0.5547),
    ],
};

/// Twistane (C10, three six-membered rings): a planar drawing, found from a
/// Tutte embedding of one ring and then relaxed. Worst bond deviation from
/// the median 0.209, nearest non-bonded pair 0.558, nearest atom to a bond
/// it is not on 0.335, no crossing.
const TWISTANE: CageTemplate = CageTemplate {
    bonds: &[
        (0, 1),
        (0, 5),
        (1, 2),
        (2, 3),
        (2, 7),
        (3, 4),
        (4, 5),
        (4, 9),
        (5, 6),
        (6, 7),
        (7, 8),
        (8, 9),
    ],
    xy: &[
        (-0.5555, 0.1534),
        (0.3771, 0.3469),
        (-0.2716, -0.3306),
        (0.5092, -0.2013),
        (1.0101, 0.4609),
        (0.0763, 0.8229),
        (-0.8978, 0.5966),
        (-1.0698, -0.4028),
        (-0.0915, -0.8600),
        (0.9135, -0.5859),
    ],
};

/// Diamantane (C14, five six-membered rings): a planar drawing, found like
/// twistane's. Worst bond deviation from the median 0.316, nearest
/// non-bonded pair 0.573, nearest atom to a bond it is not on 0.324, no
/// crossing. (Drawings with every bond within 0.01 of the median exist, but
/// they cross two bonds.)
const DIAMANTANE: CageTemplate = CageTemplate {
    bonds: &[
        (0, 1),
        (0, 5),
        (1, 2),
        (1, 13),
        (2, 3),
        (3, 4),
        (3, 11),
        (4, 5),
        (4, 9),
        (5, 6),
        (6, 7),
        (6, 12),
        (7, 8),
        (8, 9),
        (8, 10),
        (10, 11),
        (11, 12),
        (12, 13),
    ],
    xy: &[
        (0.7428, -0.9811),
        (1.3712, 0.1717),
        (0.4838, 1.0877),
        (-0.8322, 1.0530),
        (-1.3235, -0.1501),
        (-0.5547, -1.1966),
        (0.1383, -0.5590),
        (-0.5810, -0.6078),
        (0.2256, 0.1304),
        (-0.4724, -0.0420),
        (-0.7119, 0.4785),
        (0.0365, 0.7005),
        (0.7871, 0.3084),
        (0.6906, -0.3935),
    ],
};

/// The ring skeleton of artemisinin and its derivatives (sixteen atoms in
/// four rings joined by the peroxide bridge): every bond within 1e-3 of one
/// bond length, nearest non-bonded pair 0.64, nearest atom to a bond it is
/// not on 0.48, no crossing. The four atoms that carry substituents in
/// artemisinin (atoms 0, 4, 5 and 12 here) have a free stub one bond out, so
/// the methyls and the carbonyl oxygen keep clear of the rings.
const ARTEMISININ: CageTemplate = CageTemplate {
    bonds: &[
        (0, 1),
        (0, 9),
        (1, 2),
        (2, 3),
        (3, 4),
        (3, 8),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 8),
        (7, 13),
        (8, 9),
        (8, 15),
        (9, 10),
        (10, 11),
        (11, 12),
        (12, 13),
        (12, 14),
        (14, 15),
    ],
    xy: &[
        (0.2912, 1.7474),
        (1.2908, 1.7776),
        (1.7797, 0.9053),
        (1.2403, 0.0632),
        (1.8664, -0.7165),
        (1.4904, -1.6432),
        (0.4916, -1.6930),
        (-0.1214, -0.9030),
        (0.2409, 0.0291),
        (-0.2448, 0.9032),
        (-1.2356, 1.0387),
        (-2.0225, 0.4217),
        (-1.9943, -0.5779),
        (-1.1110, -1.0467),
        (-1.3486, 0.1857),
        (-0.6129, -0.4916),
    ],
};

const TEMPLATES: &[&CageTemplate] = &[&BICYCLO_111_PENTANE, &TWISTANE, &DIAMANTANE, &ARTEMISININ];

/// The graph isomorphisms from `t` onto the ring system `adj`: for each, the
/// ring-system atom that template atom `k` maps to. At most `LIMIT` are
/// returned (the largest automorphism group among the templates has 12
/// elements).
fn embeddings(adj: &[Vec<usize>], t: &CageTemplate) -> Vec<Vec<usize>> {
    const LIMIT: usize = 256;
    let n = adj.len();
    let mut tadj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for &(a, b) in t.bonds {
        tadj[a].push(b);
        tadj[b].push(a);
    }
    // Template atoms in breadth-first order, so every atom after the first
    // has an earlier neighbour that fixes its candidates.
    let mut order = vec![0usize];
    let mut queued = vec![false; n];
    queued[0] = true;
    let mut head = 0;
    while head < order.len() {
        let v = order[head];
        head += 1;
        for &w in &tadj[v] {
            if !queued[w] {
                queued[w] = true;
                order.push(w);
            }
        }
    }
    if order.len() != n {
        return Vec::new();
    }
    let mut found = Vec::new();
    let mut map = vec![usize::MAX; n];
    let mut used = vec![false; n];
    fn extend(
        depth: usize,
        order: &[usize],
        tadj: &[Vec<usize>],
        adj: &[Vec<usize>],
        map: &mut [usize],
        used: &mut [bool],
        found: &mut Vec<Vec<usize>>,
    ) {
        if found.len() >= LIMIT {
            return;
        }
        if depth == order.len() {
            found.push(map.to_vec());
            return;
        }
        let v = order[depth];
        for (c, nbs) in adj.iter().enumerate() {
            if used[c] || nbs.len() != tadj[v].len() {
                continue;
            }
            // Bonded to the image of exactly the neighbours already mapped.
            let consistent = order[..depth]
                .iter()
                .all(|&u| tadj[v].contains(&u) == nbs.contains(&map[u]));
            if !consistent {
                continue;
            }
            map[v] = c;
            used[c] = true;
            extend(depth + 1, order, tadj, adj, map, used, found);
            used[c] = false;
            map[v] = usize::MAX;
        }
    }
    extend(0, &order, &tadj, adj, &mut map, &mut used, &mut found);
    found
}

/// The drawing of a ring system from the first template that fits it:
/// adamantane-type cages, porphyrin cores, then the fixed drawings below.
pub(super) fn fixed_ring_drawing(
    mol: &Molecule,
    atoms: &[AtomIdx],
    adj: &[Vec<usize>],
    old: &[Point],
) -> Option<Vec<Point>> {
    adamantane_cage(mol, atoms, adj, old)
        .or_else(|| porphyrin_core(adj, old))
        .or_else(|| template_cage(mol, atoms, adj, old))
}

/// The drawing of a ring system (`adj`, in local indices; `substituted[i]`
/// when atom `i` has a bond outside the system) from the template of its
/// graph, if it has one. Of every mapping of the template onto the system
/// and its mirror image, the one with the fewest close pairs among the ring
/// atoms and the substituent stubs (see [`crowding`]), then the closest to
/// the current drawing `old` after the best turn. `None` when no template
/// fits, or when the drawing would crowd the substituents more than `old`
/// does.
pub(super) fn template_cage(
    mol: &Molecule,
    atoms: &[AtomIdx],
    adj: &[Vec<usize>],
    old: &[Point],
) -> Option<Vec<Point>> {
    let substituted = &substituted_atoms(mol, atoms, adj);
    let n = adj.len();
    let bond_count = graph_bonds(adj).len();
    let mut best: Option<((usize, f64), Vec<Point>)> = None;
    for t in TEMPLATES
        .iter()
        .filter(|t| t.xy.len() == n && t.bonds.len() == bond_count)
    {
        for map in embeddings(adj, t) {
            for mirror in [1.0, -1.0] {
                let mut x = vec![Point::new(0.0, 0.0); n];
                for (k, &(px, py)) in t.xy.iter().enumerate() {
                    x[map[k]] = Point::new(mirror * px * BOND_LEN, py * BOND_LEN);
                }
                let fit: f64 = turn_onto(&x, old)
                    .iter()
                    .zip(old)
                    .map(|(a, b)| a.dist(b).powi(2))
                    .sum();
                let key = (crowding(adj, substituted, &x), fit);
                if best
                    .as_ref()
                    .is_none_or(|(k, _)| key.0 < k.0 || (key.0 == k.0 && key.1 < k.1 - 1e-9))
                {
                    best = Some((key, x));
                }
            }
        }
    }
    let ((crowded, _), x) = best?;
    (crowded <= crowding(adj, substituted, old)).then_some(x)
}
