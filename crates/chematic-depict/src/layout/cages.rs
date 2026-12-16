//! Defect scoring and drawings for bridged ring systems and polyhedral cages
//! (issue #1393): atoms lying on a bond they are not part of, crossing
//! bonds and non-bonded atoms closer than half a bond.

use super::*;
use crate::fmath::DetMath;

/// How close (in bond lengths) an atom may come to a bond it is not part of.
pub(super) const ON_BOND: f64 = 0.3;
const RELAX_DEPTH: usize = 100;
/// How close (in bond lengths) two non-bonded atoms may come, with a margin
/// over half a bond so a drawing scaled to its median bond keeps them apart.
const CLOSE: f64 = 0.52;

/// The bonds of a ring-system graph, each once (`i < j`).
pub(super) fn graph_bonds(adj: &[Vec<usize>]) -> Vec<(usize, usize)> {
    let mut bonds = Vec::new();
    for (i, nbs) in adj.iter().enumerate() {
        for &j in nbs {
            if i < j {
                bonds.push((i, j));
            }
        }
    }
    bonds
}

/// Distance from `p` to the segment `a`–`b`.
pub(super) fn segment_distance(p: Point, a: Point, b: Point) -> f64 {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let len2 = dx * dx + dy * dy;
    if len2 < 1e-18 {
        return p.dist(&a);
    }
    let t = (((p.x - a.x) * dx + (p.y - a.y) * dy) / len2).clamp(0.0, 1.0);
    p.dist(&Point::new(a.x + t * dx, a.y + t * dy))
}

/// Worst bond deviation, in bond lengths, above which a ring system's
/// polygon drawing is redrawn by `untangle_bridged_system`.
pub(super) const STRETCHED_BOND: f64 = 0.35;

/// How far the worst bond of a drawing is from one bond length, in bond
/// lengths.
pub(super) fn bond_spread(adj: &[Vec<usize>], x: &[Point]) -> f64 {
    let mut worst: f64 = 0.0;
    for (i, row) in adj.iter().enumerate() {
        for &j in row {
            worst = worst.max((x[i].dist(&x[j]) / BOND_LEN - 1.0).abs());
        }
    }
    worst
}

/// Whether each atom of a ring system has a bond outside it.
pub(super) fn substituted_atoms(
    mol: &Molecule,
    atoms: &[AtomIdx],
    adj: &[Vec<usize>],
) -> Vec<bool> {
    (0..atoms.len())
        .map(|i| mol.degree(atoms[i]) > adj[i].len())
        .collect()
}

/// Non-bonded pairs closer than half of the drawing's own median bond, among
/// the ring atoms and one stub per substituted atom (`substituted[i]`). A
/// stub stands one median bond out from its atom, away from the atom's ring
/// neighbours; when they are in line with the atom, one stub goes out on
/// each side. A redraw that bends a ring atom inwards can leave its ring
/// clean but give its substituent no room (alpha-pinene's gem-dimethyl).
pub(super) fn crowding(adj: &[Vec<usize>], substituted: &[bool], x: &[Point]) -> usize {
    let mut lengths: Vec<f64> = graph_bonds(adj)
        .iter()
        .map(|&(i, j)| x[i].dist(&x[j]))
        .collect();
    lengths.sort_by(f64::total_cmp);
    let median = lengths.get(lengths.len() / 2).copied().unwrap_or(BOND_LEN);
    // Points: the ring atoms, then the stubs with the atom they hang from.
    let mut points: Vec<(Point, Option<usize>)> = x.iter().map(|&p| (p, None)).collect();
    for (i, nbs) in adj.iter().enumerate() {
        if !substituted[i] || nbs.is_empty() {
            continue;
        }
        let k = nbs.len() as f64;
        let (mx, my) = nbs.iter().fold((0.0, 0.0), |(sx, sy), &j| {
            (sx + x[j].x / k, sy + x[j].y / k)
        });
        let (dx, dy) = (x[i].x - mx, x[i].y - my);
        let len = dx.dhypot(dy);
        let dirs = if len > 0.1 * median {
            vec![(dx / len, dy / len)]
        } else {
            // In line: across the line through the first neighbour.
            let j = nbs[0];
            let (ex, ey) = (x[j].x - x[i].x, x[j].y - x[i].y);
            let e = ex.dhypot(ey).max(1e-9);
            vec![(-ey / e, ex / e), (ey / e, -ex / e)]
        };
        for (ux, uy) in dirs {
            let stub = Point::new(x[i].x + median * ux, x[i].y + median * uy);
            points.push((stub, Some(i)));
        }
    }
    // Two points are bonded when one is a stub hanging from the other, or
    // both are ring atoms bonded in the system.
    let bonded = |(a, sa): (usize, Option<usize>), (b, sb): (usize, Option<usize>)| match (sa, sb) {
        (None, None) => adj[a].contains(&b),
        (Some(i), None) => i == b,
        (None, Some(j)) => j == a,
        (Some(i), Some(j)) => i == j,
    };
    let mut count = 0;
    for a in 0..points.len() {
        for b in a + 1..points.len() {
            if !bonded((a, points[a].1), (b, points[b].1))
                && points[a].0.dist(&points[b].0) < 0.5 * median
            {
                count += 1;
            }
        }
    }
    count
}

/// The defects of a drawing of a ring system, as one number: how far
/// non-bonded pairs fall inside half a bond, how far atoms fall inside
/// [`ON_BOND`] of a bond they are not on, and one bond length for each pair
/// of crossing bonds. Zero for a clean drawing.
pub(super) fn defects(adj: &[Vec<usize>], x: &[Point]) -> f64 {
    let n = x.len();
    let bonds = graph_bonds(adj);
    let mut total = 0.0;
    for i in 0..n {
        for j in i + 1..n {
            if !adj[i].contains(&j) {
                total += (CLOSE * BOND_LEN - x[i].dist(&x[j])).max(0.0);
            }
        }
        for &(a, b) in &bonds {
            if a != i && b != i {
                total += (ON_BOND * BOND_LEN - segment_distance(x[i], x[a], x[b])).max(0.0);
            }
        }
    }
    for (k, &(a, b)) in bonds.iter().enumerate() {
        for &(c, d) in &bonds[k + 1..] {
            if a != c && a != d && b != c && b != d && segments_intersect(x[a], x[b], x[c], x[d]) {
                total += BOND_LEN;
            }
        }
    }
    total
}

/// Pushes atoms off bonds they are not part of and apart from non-bonded
/// atoms closer than half a bond, moving the atom and the bond's two ends in
/// opposite directions. One pass; returns whether anything moved.
pub(super) fn push_apart(adj: &[Vec<usize>], bonds: &[(usize, usize)], x: &mut [Point]) -> bool {
    let n = x.len();
    let mut moved = false;
    for i in 0..n {
        for &(a, b) in bonds {
            if a == i || b == i {
                continue;
            }
            let reach = 0.45 * BOND_LEN;
            let (pa, pb) = (x[a], x[b]);
            let (dx, dy) = (pb.x - pa.x, pb.y - pa.y);
            let len2 = (dx * dx + dy * dy).max(1e-18);
            let t = (((x[i].x - pa.x) * dx + (x[i].y - pa.y) * dy) / len2).clamp(0.0, 1.0);
            let foot = Point::new(pa.x + t * dx, pa.y + t * dy);
            let d = x[i].dist(&foot);
            if d >= reach {
                continue;
            }
            let (ux, uy) = if d > 1e-9 {
                ((x[i].x - foot.x) / d, (x[i].y - foot.y) / d)
            } else {
                // On the bond: leave along its normal.
                let l = len2.sqrt();
                (-dy / l, dx / l)
            };
            let s = 0.5 * (reach - d);
            x[i] = Point::new(x[i].x + s * ux, x[i].y + s * uy);
            for (e, w) in [(a, 1.0 - t), (b, t)] {
                x[e] = Point::new(x[e].x - s * w * ux, x[e].y - s * w * uy);
            }
            moved = true;
        }
        for j in i + 1..n {
            if adj[i].contains(&j) {
                continue;
            }
            let d = x[i].dist(&x[j]);
            let reach = 0.55 * BOND_LEN;
            if d >= reach {
                continue;
            }
            let (ux, uy) = if d > 1e-9 {
                ((x[i].x - x[j].x) / d, (x[i].y - x[j].y) / d)
            } else {
                let angle = (i * 7 + j * 13) as f64;
                (angle.dcos(), angle.dsin())
            };
            let s = 0.25 * (reach - d);
            x[i] = Point::new(x[i].x + s * ux, x[i].y + s * uy);
            x[j] = Point::new(x[j].x - s * ux, x[j].y - s * uy);
            moved = true;
        }
    }
    moved
}

/// The simple cycles formed by the symmetric difference of the bonds of all,
/// two or three of `rings`, each in ring order (deduplicated, in a fixed
/// order).
fn combined_cycles(rings: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let edges = |r: &[usize]| -> Vec<(usize, usize)> {
        (0..r.len())
            .map(|k| {
                let (a, b) = (r[k], r[(k + 1) % r.len()]);
                (a.min(b), a.max(b))
            })
            .collect()
    };
    let ring_edges: Vec<Vec<(usize, usize)>> = rings.iter().map(|r| edges(r)).collect();
    let xor = |sets: &[&Vec<(usize, usize)>]| -> Vec<(usize, usize)> {
        let mut all: Vec<(usize, usize)> = sets.iter().flat_map(|s| s.iter().copied()).collect();
        all.sort_unstable();
        let mut out = Vec::new();
        let mut k = 0;
        while k < all.len() {
            let mut m = k;
            while m < all.len() && all[m] == all[k] {
                m += 1;
            }
            if (m - k) % 2 == 1 {
                out.push(all[k]);
            }
            k = m;
        }
        out
    };
    // All rings together: the face a polyhedron's smallest set of rings
    // leaves out (cubane's sixth face).
    let all: Vec<&Vec<(usize, usize)>> = ring_edges.iter().collect();
    let mut combos: Vec<Vec<(usize, usize)>> = vec![xor(&all)];
    let r = rings.len();
    for a in 0..r {
        for b in a + 1..r {
            combos.push(xor(&[&ring_edges[a], &ring_edges[b]]));
            for c in b + 1..r {
                combos.push(xor(&[&ring_edges[a], &ring_edges[b], &ring_edges[c]]));
            }
        }
    }
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    let mut seen: Vec<Vec<usize>> = Vec::new();
    for es in combos {
        let Some(cycle) = edges_to_cycle(&es) else {
            continue;
        };
        let mut key = cycle.clone();
        key.sort_unstable();
        if !seen.contains(&key) {
            seen.push(key);
            cycles.push(cycle);
        }
    }
    cycles
}

/// The atoms of `edges` in cycle order when they form one simple cycle.
fn edges_to_cycle(edges: &[(usize, usize)]) -> Option<Vec<usize>> {
    if edges.len() < 3 {
        return None;
    }
    let nbs = |v: usize| -> Vec<usize> {
        edges
            .iter()
            .filter_map(|&(a, b)| {
                if a == v {
                    Some(b)
                } else if b == v {
                    Some(a)
                } else {
                    None
                }
            })
            .collect()
    };
    let start = edges[0].0;
    let mut cycle = vec![start];
    let mut prev = usize::MAX;
    let mut cur = start;
    loop {
        let next = nbs(cur);
        if next.len() != 2 {
            return None;
        }
        let step = if next[0] != prev { next[0] } else { next[1] };
        if step == start {
            break;
        }
        if cycle.contains(&step) {
            return None;
        }
        prev = cur;
        cur = step;
        cycle.push(cur);
    }
    (cycle.len() == edges.len()).then_some(cycle)
}

/// Whether `ring` (local indices) is a face of a 3-connected planar graph:
/// no chord, and the rest of the graph stays connected without it.
fn is_face(adj: &[Vec<usize>], ring: &[usize]) -> bool {
    let n = adj.len();
    let k = ring.len();
    for (p, &a) in ring.iter().enumerate() {
        for (q, &b) in ring.iter().enumerate().skip(p + 1) {
            let consecutive = q == p + 1 || (p == 0 && q == k - 1);
            if !consecutive && adj[a].contains(&b) {
                return false;
            }
        }
    }
    let mut seen = vec![false; n];
    for &a in ring {
        seen[a] = true;
    }
    let Some(start) = (0..n).find(|&i| !seen[i]) else {
        return false;
    };
    let mut stack = vec![start];
    seen[start] = true;
    while let Some(v) = stack.pop() {
        for &w in &adj[v] {
            if !seen[w] {
                seen[w] = true;
                stack.push(w);
            }
        }
    }
    seen.iter().all(|&s| s)
}

/// A Schlegel drawing of a planar ring system (cubane, prismane,
/// dodecahedrane, fullerenes, twistane, basketane): one face as a regular
/// polygon outside, every other atom placed inside by a weighted Tutte
/// embedding (each atom at the weighted mean of its neighbours), so no bonds
/// cross and no atom lies on a bond. The weights are then evened out a few
/// times, which keeps the drawing planar and lengthens the short inner
/// bonds, and the drawing is relaxed by [`relax_keeping_clean`]. The largest
/// faces are tried as the outer one; of the clean drawings, the one with the
/// fewest atoms with a substituent (`substituted`) inside the outer face,
/// then the most even bonds, or its mirror image, whichever is closer to
/// `old`. `None` when no face gives a clean drawing.
pub(super) fn schlegel_drawing(
    adj: &[Vec<usize>],
    rings: &[Vec<usize>],
    substituted: &[bool],
    old: &[Point],
) -> Option<Vec<Point>> {
    let bonds = graph_bonds(adj);
    let spread = |x: &[Point]| {
        bonds
            .iter()
            .map(|&(a, b)| (x[a].dist(&x[b]) / BOND_LEN - 1.0).abs())
            .fold(0.0, f64::max)
    };
    let mut best: Option<((usize, f64), Vec<Point>)> = None;
    for (outer, x) in tutte_drawings(adj, rings) {
        if defects(adj, &x) > 0.0 {
            continue;
        }
        let inside = (0..adj.len())
            .filter(|&i| substituted[i] && !outer.contains(&i))
            .count();
        let key = (inside, spread(&x));
        if best
            .as_ref()
            .is_none_or(|(k, _)| key.0 < k.0 || (key.0 == k.0 && key.1 < k.1 - 1e-9))
        {
            best = Some((key, x));
        }
    }
    let (_, x) = best?;
    let mirrored: Vec<Point> = x.iter().map(|p| Point::new(-p.x, p.y)).collect();
    let fit = |y: &[Point]| {
        turn_onto(y, old)
            .iter()
            .zip(old)
            .map(|(a, b)| a.dist(b).powi(2))
            .sum::<f64>()
    };
    Some(if fit(&mirrored) < fit(&x) {
        mirrored
    } else {
        x
    })
}

/// The weighted Tutte drawings of a ring system (see [`schlegel_drawing`])
/// with their outer faces, one for each of up to twelve of the largest
/// candidate faces: cycles with no chord whose removal leaves the rest
/// connected, among the rings and, for systems of at most eight rings, the
/// cycles that all, two or three rings make together. Each is scaled and
/// relaxed but may still have defects (a system that is not 3-connected
/// folds onto a separating pair).
fn tutte_drawings(adj: &[Vec<usize>], rings: &[Vec<usize>]) -> Vec<(Vec<usize>, Vec<Point>)> {
    let n = adj.len();
    if n < 4 || adj.iter().any(|nbs| nbs.len() < 2) {
        return Vec::new();
    }
    let mut faces: Vec<Vec<usize>> = rings
        .iter()
        .filter(|r| r.len() >= 3 && r.len() < n && is_face(adj, r))
        .cloned()
        .collect();
    // A polyhedron's smallest set of rings misses one face (cubane's
    // sixth), and a bridged system's best outer face may not be one of its
    // rings: also try the cycles that all, two or three rings make together.
    if rings.len() <= 8 {
        for cycle in combined_cycles(rings) {
            if cycle.len() < n && !faces.contains(&cycle) && is_face(adj, &cycle) {
                faces.push(cycle);
            }
        }
    }
    faces.sort_by_key(|r| std::cmp::Reverse(r.len()));
    let bonds = graph_bonds(adj);
    faces
        .iter()
        .take(12)
        .filter_map(|outer| Some((outer.clone(), tutte_drawing(adj, &bonds, outer)?)))
        .collect()
}

/// The weighted Tutte drawing with `outer` as the outer face (see
/// [`schlegel_drawing`]), scaled to a median bond of one bond length and
/// relaxed; `None` when every bond collapsed.
fn tutte_drawing(
    adj: &[Vec<usize>],
    bonds: &[(usize, usize)],
    outer: &[usize],
) -> Option<Vec<Point>> {
    let n = adj.len();
    let k = outer.len();
    let mut fixed = vec![false; n];
    let mut x = vec![Point::new(0.0, 0.0); n];
    let radius = ring_radius(k);
    for (p, &a) in outer.iter().enumerate() {
        let angle = std::f64::consts::FRAC_PI_2 + 2.0 * std::f64::consts::PI * p as f64 / k as f64;
        x[a] = Point::new(radius * angle.dcos(), radius * angle.dsin());
        fixed[a] = true;
    }
    let mut weight: Vec<Vec<f64>> = adj.iter().map(|nbs| vec![1.0; nbs.len()]).collect();
    let solve = |x: &mut [Point], weight: &[Vec<f64>]| {
        for _ in 0..5000 {
            let mut moved: f64 = 0.0;
            for i in (0..n).filter(|&i| !fixed[i]) {
                let (mut sx, mut sy, mut sw) = (0.0, 0.0, 0.0);
                for (slot, &j) in adj[i].iter().enumerate() {
                    let w = weight[i][slot];
                    sx += w * x[j].x;
                    sy += w * x[j].y;
                    sw += w;
                }
                let next = Point::new(sx / sw, sy / sw);
                moved = moved.max(next.dist(&x[i]));
                x[i] = next;
            }
            if moved < 1e-7 * BOND_LEN {
                break;
            }
        }
    };
    solve(&mut x, &weight);
    let median_bond = |x: &[Point]| {
        let mut lens: Vec<f64> = bonds.iter().map(|&(a, b)| x[a].dist(&x[b])).collect();
        lens.sort_by(f64::total_cmp);
        lens[lens.len() / 2]
    };
    for _ in 0..8 {
        let m = median_bond(&x);
        for i in 0..n {
            for (slot, &j) in adj[i].iter().enumerate() {
                // Both ends of a bond see the same length, so the weights
                // stay symmetric.
                let len = x[i].dist(&x[j]).max(1e-9);
                weight[i][slot] = (weight[i][slot] * len / m).clamp(1e-3, 1e3);
            }
        }
        solve(&mut x, &weight);
    }
    let m = median_bond(&x);
    if m < 1e-9 {
        return None;
    }
    let scale = BOND_LEN / m;
    for p in &mut x {
        *p = Point::new(p.x * scale, p.y * scale);
    }
    relax_keeping_clean(adj, &mut x);
    bend_straight_atoms(adj, &mut x);
    Some(x)
}

/// Evens out bond lengths and angles of a clean drawing by damped stress
/// majorization on graph distances up to three bonds (targets 1, √3 and 2.5
/// bond lengths), one sweep at a time, while a drawing with defects also
/// has its atoms pushed off bonds and apart ([`push_apart`]). Stops before
/// the first sweep that would add to the defects, so `x` is left clean if it
/// was.
pub(super) fn relax_keeping_clean(adj: &[Vec<usize>], x: &mut Vec<Point>) {
    let n = x.len();
    let bonds = graph_bonds(adj);
    let mut current = defects(adj, x);
    // Pairs within three bonds, with their targets.
    let mut near: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for (s, row) in near.iter_mut().enumerate() {
        let mut depth = vec![usize::MAX; n];
        depth[s] = 0;
        let mut queue = VecDeque::from([s]);
        while let Some(v) = queue.pop_front() {
            if depth[v] == RELAX_DEPTH {
                continue;
            }
            for &w in &adj[v] {
                if depth[w] == usize::MAX {
                    depth[w] = depth[v] + 1;
                    queue.push_back(w);
                }
            }
        }
        for (t, &d) in depth.iter().enumerate() {
            let target = match d {
                0 | usize::MAX => continue,
                1 => 1.0,
                2 => 3f64.sqrt(),
                3 => 2.5,
                d => d as f64 * 0.85,
            };
            row.push((t, target * BOND_LEN));
        }
    }
    for _ in 0..300 {
        let mut y = x.clone();
        let mut moved: f64 = 0.0;
        for i in 0..n {
            let (mut sx, mut sy, mut sw) = (0.0, 0.0, 0.0);
            for &(j, d) in &near[i] {
                let w = 1.0 / (d * d);
                let (dx, dy) = (y[i].x - y[j].x, y[i].y - y[j].y);
                let len = (dx * dx + dy * dy).sqrt().max(1e-9);
                sx += w * (y[j].x + d * dx / len);
                sy += w * (y[j].y + d * dy / len);
                sw += w;
            }
            let target = Point::new(sx / sw, sy / sw);
            let next = Point::new(0.5 * (y[i].x + target.x), 0.5 * (y[i].y + target.y));
            moved = moved.max(next.dist(&y[i]));
            y[i] = next;
        }
        if current > 0.0 {
            push_apart(adj, &bonds, &mut y);
        }
        let mut after = defects(adj, &y);
        // A step that adds a defect is shortened (to a sixteenth at most);
        // then, on a drawing with defects, only pushed apart.
        let mut fraction = 1.0;
        while after > current && fraction > 0.1 {
            fraction *= 0.5;
            y = x
                .iter()
                .zip(&y)
                .map(|(a, b)| Point::new(a.x + 0.5 * (b.x - a.x), a.y + 0.5 * (b.y - a.y)))
                .collect();
            after = defects(adj, &y);
        }
        if after > current && current > 0.0 {
            y = x.clone();
            push_apart(adj, &bonds, &mut y);
            after = defects(adj, &y);
        }
        if after > current || (after == current && current > 0.0) {
            break;
        }
        *x = y;
        current = after;
        if moved < 1e-4 * BOND_LEN {
            break;
        }
    }
}

/// Bends atoms with two ring bonds drawn in a straight line (a Tutte
/// drawing puts them on the line between their neighbours, and the drawing
/// then labels them as linear carbons): each is moved off the line, to
/// whichever side adds no defect.
fn bend_straight_atoms(adj: &[Vec<usize>], x: &mut [Point]) {
    let start = defects(adj, x);
    for i in 0..x.len() {
        if adj[i].len() != 2 {
            continue;
        }
        let (a, b) = (x[adj[i][0]], x[adj[i][1]]);
        let (ux, uy) = (a.x - x[i].x, a.y - x[i].y);
        let (vx, vy) = (b.x - x[i].x, b.y - x[i].y);
        let (dot, cross) = (ux * vx + uy * vy, ux * vy - uy * vx);
        let lengths = (ux * ux + uy * uy) * (vx * vx + vy * vy);
        // Within about 10° of straight.
        if dot >= 0.0 || cross * cross > 0.03 * lengths {
            continue;
        }
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let len = (dx * dx + dy * dy).sqrt().max(1e-9);
        let (nx, ny) = (-dy / len, dx / len);
        let at = x[i];
        for side in [1.0, -1.0] {
            let shift = side * 0.3 * BOND_LEN;
            x[i] = Point::new(at.x + shift * nx, at.y + shift * ny);
            if defects(adj, x) <= start {
                break;
            }
            x[i] = at;
        }
    }
}

/// The Schlegel drawing ([`schlegel_drawing`]) of a ring system (`atoms`,
/// its graph `adj` and `rings` in local indices) turned onto `old`, for a
/// system that stress majorization leaves with a defect. A system that is
/// not a polyhedron (an atom with two ring bonds) can fold its Tutte drawing
/// onto a separating pair, with bonds several bond lengths long (morphine):
/// its drawing is kept only when every bond stays within twice the bond
/// length.
pub(super) fn schlegel_fallback(
    mol: &Molecule,
    atoms: &[AtomIdx],
    adj: &[Vec<usize>],
    rings: &[Vec<usize>],
    old: &[Point],
) -> Option<Vec<Point>> {
    let polyhedral = adj.iter().all(|nbs| nbs.len() >= 3);
    let substituted = substituted_atoms(mol, atoms, adj);
    let t = schlegel_drawing(adj, rings, &substituted, old)?;
    let even = graph_bonds(adj)
        .iter()
        .all(|&(a, b)| t[a].dist(&t[b]) <= 2.0 * BOND_LEN);
    (polyhedral || even).then(|| turn_onto(&t, old))
}
