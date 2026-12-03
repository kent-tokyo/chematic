//! Bond perception from Cartesian coordinates, for coordinate-only formats
//! written to graph formats.
//!
//! 1. Connectivity: atoms `i`, `j` are bonded when
//!    `0.4 Å < d(i, j) <= r_i + r_j + tolerance` (covalent radii), found
//!    with a spatial grid, so any size works. An atom with more neighbors
//!    than its element allows loses its longest bonds.
//! 2. Bond orders: each atom's target valence is its smallest normal
//!    valence that is at least its degree. Atoms with valence left over are
//!    paired along bonds by maximum matching (Edmonds' blossom algorithm),
//!    raising the bond order once per round, so conjugated systems get a
//!    Kekulé structure and nitriles/alkynes reach triple bonds.
//! 3. Leftovers: a hypervalent neighbor (S, P, halogens, …) moves to its next
//!    normal valence; nitro-like N gets +1 with a −1 terminal O/S;
//!    four-coordinate N gets +1 and four-coordinate B −1. Atoms still short
//!    of valence keep no implicit hydrogens (radicals); hydrogens are never
//!    invented.
//!
//! When the format may omit hydrogens (PDB) and the structure has no
//! hydrogen atom, hydrogens are taken as implicit instead: an atom may only gain
//! multiple bonds its geometry allows (mean bond angle above 115° for one,
//! above 155° for two; a terminal atom by a bond shorter than 0.92 or 0.84 of
//! the covalent radius sum), and valence left over becomes implicit
//! hydrogens.

use std::collections::HashMap;

use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};

const NONE: usize = usize::MAX;
const MIN_BOND: f64 = 0.4;

/// Largest number of bonds an element may form (Open Babel's element table
/// values for the common elements; 6 otherwise).
fn max_bonds(atomic_number: u8) -> usize {
    match atomic_number {
        1 => 1,
        2 | 10 | 18 | 36 | 54 | 86 => 0,
        9 => 1,
        17 | 35 | 53 => 4,
        5..=7 => 4,
        8 => 2,
        14 | 15 | 16 | 33 | 34 | 52 => 6,
        3 | 11 | 19 | 37 | 55 => 6,
        _ => 12,
    }
}

/// Perceive a molecular graph. `elements[i]` is `None` for a dummy atom,
/// which is kept unbonded as a wildcard.
pub(crate) fn perceive(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    tolerance: f64,
    may_omit_hydrogens: bool,
    total_charge: Option<i32>,
    residues: Option<&[super::HubResidueAtom]>,
) -> Molecule {
    let n = elements.len();
    let implicit_h = may_omit_hydrogens
        && !elements
            .iter()
            .any(|e| e.is_some_and(|e| e.atomic_number() == 1));
    let mut neighbors = connectivity(elements, positions, tolerance);
    trim_overbonded(elements, positions, &mut neighbors);
    let edges: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| {
            neighbors[i]
                .iter()
                .filter(move |&&j| j > i)
                .map(move |&j| (i, j))
        })
        .collect();
    // Standard residues take their bond orders from templates and are left
    // out of the matching.
    let template: Vec<bool> = (0..n)
        .map(|i| residues.is_some_and(|r| super::residues::is_standard(&r[i].residue_name)))
        .collect();
    let base: Vec<u8> = edges
        .iter()
        .map(|&(a, b)| {
            let Some(r) = residues else { return 1 };
            let (x, y) = (&r[a], &r[b]);
            let same = x.residue_name == y.residue_name
                && x.residue_number == y.residue_number
                && x.chain == y.chain;
            if template[a]
                && same
                && super::residues::is_double_bond(&x.residue_name, &x.atom_name, &y.atom_name)
            {
                2
            } else {
                1
            }
        })
        .collect();
    let mut order = base.clone();
    // Bond length over the covalent radius sum: short bonds are paired first.
    let ratio: Vec<f64> = edges
        .iter()
        .map(|&(a, b)| match (elements[a], elements[b]) {
            (Some(x), Some(y)) => {
                distance(&positions[a], &positions[b])
                    / (x.covalent_radius() as f64 + y.covalent_radius() as f64)
            }
            _ => 1.0,
        })
        .collect();
    let mut charge = vec![0i8; n];
    let degree: Vec<usize> = neighbors.iter().map(Vec::len).collect();
    let mut target: Vec<i32> = (0..n)
        .map(|i| match elements[i] {
            Some(e) => initial_target(e, degree[i], &mut charge[i]),
            None => degree[i] as i32,
        })
        .collect();
    if implicit_h {
        for i in 0..n {
            let Some(e) = elements[i] else { continue };
            let extra = geometric_capacity(i, e, &neighbors, positions, elements);
            target[i] = target[i].min(degree[i] as i32 + extra);
        }
    }
    for i in 0..n {
        if template[i] {
            target[i] = edges
                .iter()
                .zip(&base)
                .filter(|((a, b), _)| *a == i || *b == i)
                .map(|(_, &o)| o as i32)
                .sum();
        }
    }
    assign_orders(&edges, &degree, &ratio, &base, &mut order, &target, n);
    // Leftover repair rounds (bounded).
    for _ in 0..4 {
        let left = leftover(&edges, &order, &target, n);
        if !left.iter().any(|&r| r > 0) {
            break;
        }
        let mut changed = false;
        for i in 0..n {
            // Only terminal atoms (S=O, P=O, nitro O) pull a neighbor up a
            // valence; ring atoms never make a ring S or Se hypervalent.
            if left[i] <= 0 || degree[i] != 1 {
                continue;
            }
            for &j in &neighbors[i] {
                let Some(e) = elements[j] else { continue };
                if left[j] != 0 || template[j] {
                    continue;
                }
                // Only hypervalent main-group elements move up a valence; a
                // carbon capped by its geometry must stay capped.
                let hypervalent =
                    matches!(e.atomic_number(), 15 | 16 | 17 | 33 | 34 | 35 | 52 | 53);
                let valences = e.normal_valences();
                if let Some(&next) = valences
                    .iter()
                    .find(|&&v| hypervalent && v as i32 > target[j])
                {
                    target[j] = next as i32;
                    changed = true;
                    break;
                }
                if e.atomic_number() == 7 && charge[j] == 0 && degree[j] == 3 {
                    charge[j] = 1;
                    target[j] += 1;
                    changed = true;
                    break;
                }
            }
        }
        if !changed {
            break;
        }
        assign_orders(&edges, &degree, &ratio, &base, &mut order, &target, n);
    }
    let left = leftover(&edges, &order, &target, n);
    // A stated negative total charge goes to atoms left one bond short,
    // electronegative ones first.
    let mut deficit = total_charge.map_or(0, |q| {
        q - charge.iter().map(|&c| c as i32).sum::<i32>()
            + (0..n)
                .filter(|&i| {
                    terminal_chalcogen_anion(i, elements, &degree, &left, &neighbors, &charge)
                })
                .count() as i32
    });
    for z in [8u8, 16, 7, 6] {
        for i in 0..n {
            if deficit >= 0 {
                break;
            }
            if left[i] == 1
                && charge[i] == 0
                && elements[i].is_some_and(|e| e.atomic_number() == z)
                && !terminal_chalcogen_anion(i, elements, &degree, &left, &neighbors, &charge)
            {
                charge[i] = -1;
                deficit += 1;
            }
        }
    }
    let mut builder = MoleculeBuilder::new();
    for i in 0..n {
        let mut atom = match elements[i] {
            Some(e) => Atom::new(e),
            None => {
                let mut a = Atom::new(Element::C);
                a.wildcard = true;
                a
            }
        };
        if terminal_chalcogen_anion(i, elements, &degree, &left, &neighbors, &charge) {
            charge[i] = -1;
        }
        atom.charge = charge[i];
        // Every hydrogen of a coordinate file is an atom: never add implicit
        // hydrogens, and leave unsatisfied valence as radicals. Without any
        // hydrogen atom, hydrogens are implicit.
        if !implicit_h {
            atom.hydrogen_count = Some(0);
        }
        builder.add_atom(atom);
    }
    for (k, &(a, b)) in edges.iter().enumerate() {
        let bond = match order[k] {
            1 => BondOrder::Single,
            2 => BondOrder::Double,
            _ => BondOrder::Triple,
        };
        builder
            .add_bond(AtomIdx(a as u32), AtomIdx(b as u32), bond)
            .expect("perceived bond endpoints are valid atoms");
    }
    builder.build()
}

/// A terminal O/S one bond short next to a cation (nitro-like): −1.
fn terminal_chalcogen_anion(
    i: usize,
    elements: &[Option<Element>],
    degree: &[usize],
    left: &[i32],
    neighbors: &[Vec<usize>],
    charge: &[i8],
) -> bool {
    matches!(elements[i].map(|e| e.atomic_number()), Some(8 | 16))
        && degree[i] == 1
        && left[i] == 1
        && charge[i] == 0
        && neighbors[i].iter().any(|&j| charge[j] > 0)
}

fn initial_target(e: Element, degree: usize, charge: &mut i8) -> i32 {
    let z = e.atomic_number();
    if z == 7 && degree == 4 {
        *charge = 1;
        return 4;
    }
    if z == 5 && degree == 4 {
        *charge = -1;
        return 4;
    }
    let valences = e.normal_valences();
    if valences.is_empty() {
        return degree as i32;
    }
    valences
        .iter()
        .find(|&&v| v as usize >= degree)
        .map(|&v| v as i32)
        .unwrap_or(degree as i32)
}

/// Number of multiple-bond increments the geometry allows at atom `i`.
fn geometric_capacity(
    i: usize,
    e: Element,
    neighbors: &[Vec<usize>],
    positions: &[[f64; 3]],
    elements: &[Option<Element>],
) -> i32 {
    let list = &neighbors[i];
    match list.len() {
        0 => 0,
        1 => {
            let j = list[0];
            let Some(f) = elements[j] else { return 0 };
            let sum = e.covalent_radius() as f64 + f.covalent_radius() as f64;
            let ratio = distance(&positions[i], &positions[j]) / sum;
            if ratio < 0.84 {
                2
            } else if ratio < 0.92 {
                1
            } else {
                0
            }
        }
        _ => {
            let mut total = 0.0;
            let mut count = 0.0;
            for (a, &j) in list.iter().enumerate() {
                for &k in &list[a + 1..] {
                    total += angle(&positions[j], &positions[i], &positions[k]);
                    count += 1.0;
                }
            }
            let mean = total / count;
            if mean > 155.0 {
                2
            } else if mean > 115.0 {
                1
            } else {
                0
            }
        }
    }
}

fn angle(a: &[f64; 3], center: &[f64; 3], b: &[f64; 3]) -> f64 {
    let u = [a[0] - center[0], a[1] - center[1], a[2] - center[2]];
    let v = [b[0] - center[0], b[1] - center[1], b[2] - center[2]];
    let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let norm = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt()
        * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if norm == 0.0 {
        return 0.0;
    }
    (dot / norm).clamp(-1.0, 1.0).acos().to_degrees()
}

fn leftover(edges: &[(usize, usize)], order: &[u8], target: &[i32], n: usize) -> Vec<i32> {
    let mut used = vec![0i32; n];
    for (k, &(a, b)) in edges.iter().enumerate() {
        used[a] += order[k] as i32;
        used[b] += order[k] as i32;
    }
    (0..n).map(|i| target[i] - used[i]).collect()
}

/// Bonds at most this fraction of the covalent radius sum are matched before
/// longer ones.
const SHORT_BOND: f64 = 0.93;

/// Raise bond orders by repeated maximum matchings of atoms with valence
/// left over, starting again from single bonds. Each round first matches
/// short bonds only, then extends the matching over every candidate bond.
fn assign_orders(
    edges: &[(usize, usize)],
    degree: &[usize],
    ratio: &[f64],
    base: &[u8],
    order: &mut [u8],
    target: &[i32],
    n: usize,
) {
    order.copy_from_slice(base);
    for _round in 0..2 {
        let left = leftover(edges, order, target, n);
        let candidates: Vec<usize> = (0..edges.len())
            .filter(|&k| {
                let (a, b) = edges[k];
                order[k] < 3 && left[a] > 0 && left[b] > 0
            })
            .collect();
        if candidates.is_empty() {
            return;
        }
        let mut candidates = candidates;
        // Bonds to terminal atoms (C=O, S=O, C#N) first, then by length.
        let terminal = |k: usize| degree[edges[k].0] == 1 || degree[edges[k].1] == 1;
        candidates.sort_by(|&a, &b| {
            terminal(b)
                .cmp(&terminal(a))
                .then(ratio[a].total_cmp(&ratio[b]))
        });
        let mut local: HashMap<usize, usize> = HashMap::new();
        let mut atoms: Vec<usize> = Vec::new();
        for &k in &candidates {
            for v in [edges[k].0, edges[k].1] {
                local.entry(v).or_insert_with(|| {
                    atoms.push(v);
                    atoms.len() - 1
                });
            }
        }
        let mut short: Vec<Vec<usize>> = vec![Vec::new(); atoms.len()];
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); atoms.len()];
        let mut edge_of: HashMap<(usize, usize), usize> = HashMap::new();
        for &k in &candidates {
            let (a, b) = (local[&edges[k].0], local[&edges[k].1]);
            adj[a].push(b);
            adj[b].push(a);
            if ratio[k] <= SHORT_BOND {
                short[a].push(b);
                short[b].push(a);
            }
            edge_of.insert((a.min(b), a.max(b)), k);
        }
        // Greedy start in bond-length order (shortest first), then augment:
        // augmenting paths only grow the matching, so a short bond stays
        // paired unless the larger matching needs otherwise.
        let mut mate = vec![NONE; atoms.len()];
        for &k in &candidates {
            let (a, b) = (local[&edges[k].0], local[&edges[k].1]);
            if ratio[k] <= SHORT_BOND && mate[a] == NONE && mate[b] == NONE {
                mate[a] = b;
                mate[b] = a;
            }
        }
        let mate = max_matching(&short, mate);
        let mate = max_matching(&adj, mate);
        for (v, &w) in mate.iter().enumerate() {
            if w != NONE && v < w {
                order[edge_of[&(v, w)]] += 1;
            }
        }
    }
}

fn connectivity(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    tolerance: f64,
) -> Vec<Vec<usize>> {
    let n = elements.len();
    let radius: Vec<f64> = elements
        .iter()
        .map(|e| e.map_or(0.0, |e| e.covalent_radius() as f64))
        .collect();
    let max_r = radius.iter().copied().fold(0.0, f64::max);
    let cell = (2.0 * max_r + tolerance).max(1.0);
    let key = |p: &[f64; 3]| {
        [
            (p[0] / cell).floor() as i64,
            (p[1] / cell).floor() as i64,
            (p[2] / cell).floor() as i64,
        ]
    };
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (i, p) in positions.iter().enumerate() {
        if elements[i].is_some() {
            grid.entry(key(p)).or_default().push(i);
        }
    }
    let mut neighbors = vec![Vec::new(); n];
    for i in 0..n {
        if elements[i].is_none() || max_bonds(elements[i].unwrap().atomic_number()) == 0 {
            continue;
        }
        let c = key(&positions[i]);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(bucket) = grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else {
                        continue;
                    };
                    for &j in bucket {
                        if j <= i || max_bonds(elements[j].unwrap().atomic_number()) == 0 {
                            continue;
                        }
                        let d = distance(&positions[i], &positions[j]);
                        if d > MIN_BOND && d <= radius[i] + radius[j] + tolerance {
                            neighbors[i].push(j);
                            neighbors[j].push(i);
                        }
                    }
                }
            }
        }
    }
    for list in &mut neighbors {
        list.sort_unstable();
    }
    neighbors
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Remove the longest bonds of atoms bonded beyond their element's maximum.
fn trim_overbonded(
    elements: &[Option<Element>],
    positions: &[[f64; 3]],
    neighbors: &mut [Vec<usize>],
) {
    let n = elements.len();
    for i in 0..n {
        let Some(e) = elements[i] else { continue };
        let max = max_bonds(e.atomic_number());
        while neighbors[i].len() > max {
            let &far = neighbors[i]
                .iter()
                .max_by(|&&a, &&b| {
                    distance(&positions[i], &positions[a])
                        .total_cmp(&distance(&positions[i], &positions[b]))
                })
                .expect("non-empty neighbor list");
            neighbors[i].retain(|&j| j != far);
            neighbors[far].retain(|&j| j != i);
        }
    }
}

/// Maximum matching of a general graph (Edmonds' blossom algorithm),
/// extending `mate` (`mate[v]` is the partner of `v`, or `NONE`). Adjacency
/// lists are tried in order, so earlier neighbors are preferred.
fn max_matching(adj: &[Vec<usize>], mut mate: Vec<usize>) -> Vec<usize> {
    let n = adj.len();
    for v in 0..n {
        if mate[v] == NONE
            && let Some(&w) = adj[v].iter().find(|&&w| mate[w] == NONE)
        {
            mate[v] = w;
            mate[w] = v;
        }
    }
    let mut search = Search::new(n);
    for root in 0..n {
        if mate[root] == NONE {
            let end = search.find_path(root, adj, &mate);
            let mut v = end;
            while v != NONE {
                let pv = search.parent[v];
                let next = mate[pv];
                mate[v] = pv;
                mate[pv] = v;
                v = next;
            }
        }
    }
    mate
}

struct Search {
    used: Vec<bool>,
    parent: Vec<usize>,
    base: Vec<usize>,
    blossom: Vec<bool>,
    queue: std::collections::VecDeque<usize>,
}

impl Search {
    fn new(n: usize) -> Self {
        Self {
            used: vec![false; n],
            parent: vec![NONE; n],
            base: (0..n).collect(),
            blossom: vec![false; n],
            queue: std::collections::VecDeque::new(),
        }
    }

    fn lca(&self, mut a: usize, mut b: usize, mate: &[usize]) -> usize {
        let mut seen = vec![false; self.base.len()];
        loop {
            a = self.base[a];
            seen[a] = true;
            if mate[a] == NONE {
                break;
            }
            a = self.parent[mate[a]];
        }
        loop {
            b = self.base[b];
            if seen[b] {
                return b;
            }
            b = self.parent[mate[b]];
        }
    }

    fn mark_path(&mut self, mut v: usize, b: usize, mut child: usize, mate: &[usize]) {
        while self.base[v] != b {
            self.blossom[self.base[v]] = true;
            self.blossom[self.base[mate[v]]] = true;
            self.parent[v] = child;
            child = mate[v];
            v = self.parent[mate[v]];
        }
    }

    fn find_path(&mut self, root: usize, adj: &[Vec<usize>], mate: &[usize]) -> usize {
        let n = adj.len();
        self.used.iter_mut().for_each(|x| *x = false);
        self.parent.iter_mut().for_each(|x| *x = NONE);
        for (i, b) in self.base.iter_mut().enumerate() {
            *b = i;
        }
        self.queue.clear();
        self.used[root] = true;
        self.queue.push_back(root);
        while let Some(v) = self.queue.pop_front() {
            for &to in &adj[v] {
                if self.base[v] == self.base[to] || mate[v] == to {
                    continue;
                }
                if to == root || (mate[to] != NONE && self.parent[mate[to]] != NONE) {
                    let current = self.lca(v, to, mate);
                    self.blossom.iter_mut().for_each(|x| *x = false);
                    self.mark_path(v, current, to, mate);
                    self.mark_path(to, current, v, mate);
                    for i in 0..n {
                        if self.blossom[self.base[i]] {
                            self.base[i] = current;
                            if !self.used[i] {
                                self.used[i] = true;
                                self.queue.push_back(i);
                            }
                        }
                    }
                } else if self.parent[to] == NONE {
                    self.parent[to] = v;
                    if mate[to] == NONE {
                        return to;
                    }
                    let next = mate[to];
                    self.used[next] = true;
                    self.queue.push_back(next);
                }
            }
        }
        NONE
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matching_on_odd_cycle_with_tail() {
        // Pentagon 0-1-2-3-4-0 plus pendant 5 on 0: perfect matching exists.
        let adj = vec![
            vec![1, 4, 5],
            vec![0, 2],
            vec![1, 3],
            vec![2, 4],
            vec![3, 0],
            vec![0],
        ];
        let mate = max_matching(&adj, vec![NONE; adj.len()]);
        assert!(mate.iter().all(|&m| m != NONE));
    }
}
