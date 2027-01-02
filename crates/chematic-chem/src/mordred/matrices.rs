//! Descriptors of the adjacency, distance, Barysz, detour and Burden matrices.

use chematic_core::{AtomIdx, BondOrder, Molecule};

use super::eigen::symmetric_eigen;
use super::properties::{PROPERTIES, property};
use super::{Context, Values};

const METHODS: [&str; 13] = [
    "SpAbs", "SpMax", "SpDiam", "SpAD", "SpMAD", "LogEE", "SM1", "VE1", "VE2", "VE3", "VR1", "VR2",
    "VR3",
];

/// Properties without charges or valence information (Barysz weights).
const BARYSZ_PROPERTIES: [&str; 8] = ["Z", "m", "v", "se", "pe", "are", "p", "i"];

pub(super) fn bond_order(order: BondOrder) -> f64 {
    match order {
        BondOrder::Double => 2.0,
        BondOrder::Triple => 3.0,
        BondOrder::Quadruple => 4.0,
        BondOrder::Aromatic => 1.5,
        BondOrder::Zero => 0.0,
        _ => 1.0,
    }
}

fn finite(x: f64) -> f64 {
    if x.is_finite() { x } else { f64::NAN }
}

/// The attributes of one symmetric matrix of `mol`, in [`METHODS`] order.
fn attributes(mol: &Molecule, matrix: &[f64]) -> [f64; 13] {
    let n = mol.atom_count();
    let (values, vectors) = symmetric_eigen(matrix, n);
    let (min, max) = (values[0], values[n - 1]);
    let mean = values.iter().sum::<f64>() / n as f64;
    let sp_abs: f64 = values.iter().map(|v| v.abs()).sum();
    let sp_ad: f64 = values.iter().map(|v| (v - mean).abs()).sum();
    let a = max.max(0.0);
    let log_ee = a + (values.iter().map(|v| (v - a).exp()).sum::<f64>() + (-a).exp()).ln();
    let trace: f64 = (0..n).map(|i| matrix[i * n + i]).sum();
    let leading = &vectors[(n - 1) * n..];
    let ve1: f64 = leading.iter().map(|v| v.abs()).sum();
    let vr1: f64 = mol
        .bonds()
        .map(|(_, bond)| {
            (leading[bond.atom1.0 as usize] * leading[bond.atom2.0 as usize]).powf(-0.5)
        })
        .sum();
    let atoms = n as f64;
    [
        sp_abs,
        max,
        max - min,
        sp_ad,
        sp_ad / atoms,
        log_ee,
        trace,
        ve1,
        ve1 / atoms,
        (0.1 * atoms * ve1).ln(),
        vr1,
        vr1 / atoms,
        (0.1 * atoms * vr1).ln(),
    ]
    .map(finite)
}

fn set_attributes(out: &mut Values, suffix: &str, values: Option<[f64; 13]>, with_sm1: bool) {
    for (i, method) in METHODS.iter().enumerate() {
        if *method == "SM1" && !with_sm1 {
            continue;
        }
        out.set(
            &format!("{method}_{suffix}"),
            values.map_or(f64::NAN, |v| v[i]),
        );
    }
}

/// Topological distances, row-major; 1e8 between fragments, as RDKit.
pub(super) fn distance_matrix(mol: &Molecule) -> Vec<f64> {
    let n = mol.atom_count();
    let mut out = vec![1e8; n * n];
    let mut queue = Vec::with_capacity(n);
    for start in 0..n {
        let row = &mut out[start * n..(start + 1) * n];
        row[start] = 0.0;
        queue.clear();
        queue.push(start);
        let mut head = 0;
        while head < queue.len() {
            let a = queue[head];
            head += 1;
            for (next, _) in mol.neighbors(AtomIdx(a as u32)) {
                let b = next.0 as usize;
                if row[b] == 1e8 {
                    row[b] = row[a] + 1.0;
                    queue.push(b);
                }
            }
        }
    }
    out
}

pub(super) fn adjacency_matrix(mol: &Molecule) -> Vec<f64> {
    let n = mol.atom_count();
    let mut out = vec![0.0; n * n];
    for (_, bond) in mol.bonds() {
        let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        out[a * n + b] = 1.0;
        out[b * n + a] = 1.0;
    }
    out
}

/// Barysz matrix of one property: shortest paths over `C^2 / (P_i P_j order)`.
fn barysz_matrix(mol: &Molecule, p: &[f64], carbon: f64) -> Option<Vec<f64>> {
    let n = mol.atom_count();
    let mut d = vec![f64::INFINITY; n * n];
    for (_, bond) in mol.bonds() {
        let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        let w = carbon * carbon / (p[a] * p[b] * bond_order(bond.order));
        if !w.is_finite() {
            return None;
        }
        d[a * n + b] = w;
        d[b * n + a] = w;
    }
    for k in 0..n {
        for i in 0..n {
            let ik = d[i * n + k];
            if ik == f64::INFINITY {
                continue;
            }
            for j in 0..n {
                let through = ik + d[k * n + j];
                if through < d[i * n + j] {
                    d[i * n + j] = through;
                }
            }
        }
    }
    for i in 0..n {
        d[i * n + i] = 1.0 - carbon / p[i];
    }
    d.iter().all(|x| x.is_finite()).then_some(d)
}

/// Longest simple path between every two atoms of a connected graph. `None`
/// when the search exceeds its step budget.
fn detour_matrix(mol: &Molecule) -> Option<Vec<f64>> {
    let n = mol.atom_count();
    let adj: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            mol.neighbors(AtomIdx(i as u32))
                .map(|(b, _)| b.0 as usize)
                .collect()
        })
        .collect();
    let blocks = biconnected_blocks(&adj);
    // Longest paths inside each block, keyed by the global atom pair.
    let mut within = vec![0u32; n * n];
    let mut budget: u64 = 20_000_000;
    let mut inside = vec![false; n];
    let mut visited = vec![false; n];
    for block in &blocks {
        for &a in block {
            inside[a] = true;
        }
        for &start in block {
            visited[start] = true;
            let ok = longest_from(
                &adj,
                &inside,
                &mut visited,
                &mut within,
                n,
                start,
                start,
                0,
                &mut budget,
            );
            visited[start] = false;
            if !ok {
                return None;
            }
        }
        for &a in block {
            inside[a] = false;
        }
    }
    // A simple path between two blocks crosses the same cut atoms every
    // time, so the lengths add up along the block tree.
    let mut member = vec![Vec::new(); n];
    for (b, block) in blocks.iter().enumerate() {
        for &a in block {
            member[a].push(b);
        }
    }
    let mut out = vec![0.0; n * n];
    let mut used = vec![false; blocks.len()];
    for start in 0..n {
        used.fill(false);
        let mut stack = vec![(start, 0u32)];
        while let Some((a, length)) = stack.pop() {
            for &b in &member[a] {
                if used[b] {
                    continue;
                }
                used[b] = true;
                for &c in &blocks[b] {
                    if c != a {
                        let total = length + within[a * n + c];
                        out[start * n + c] = f64::from(total);
                        stack.push((c, total));
                    }
                }
            }
        }
    }
    Some(out)
}

#[allow(clippy::too_many_arguments)]
fn longest_from(
    adj: &[Vec<usize>],
    inside: &[bool],
    visited: &mut [bool],
    within: &mut [u32],
    n: usize,
    start: usize,
    at: usize,
    length: u32,
    budget: &mut u64,
) -> bool {
    for &next in &adj[at] {
        if !inside[next] || visited[next] {
            continue;
        }
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        let total = length + 1;
        let best = &mut within[start * n + next];
        *best = (*best).max(total);
        visited[next] = true;
        let ok = longest_from(adj, inside, visited, within, n, start, next, total, budget);
        visited[next] = false;
        if !ok {
            return false;
        }
    }
    true
}

/// Atom sets of the biconnected components (bridges are two-atom blocks).
fn biconnected_blocks(adj: &[Vec<usize>]) -> Vec<Vec<usize>> {
    struct Search<'a> {
        adj: &'a [Vec<usize>],
        order: Vec<usize>,
        low: Vec<usize>,
        stack: Vec<(usize, usize)>,
        blocks: Vec<Vec<usize>>,
        next: usize,
    }
    impl Search<'_> {
        fn visit(&mut self, a: usize, parent: usize) {
            self.next += 1;
            self.order[a] = self.next;
            self.low[a] = self.next;
            let adj = self.adj;
            for &b in &adj[a] {
                if self.order[b] == 0 {
                    self.stack.push((a, b));
                    self.visit(b, a);
                    self.low[a] = self.low[a].min(self.low[b]);
                    if self.low[b] >= self.order[a] {
                        let mut atoms = Vec::new();
                        while let Some((x, y)) = self.stack.pop() {
                            atoms.extend([x, y]);
                            if (x, y) == (a, b) {
                                break;
                            }
                        }
                        atoms.sort_unstable();
                        atoms.dedup();
                        self.blocks.push(atoms);
                    }
                } else if b != parent && self.order[b] < self.order[a] {
                    self.stack.push((a, b));
                    self.low[a] = self.low[a].min(self.order[b]);
                }
            }
        }
    }
    let n = adj.len();
    let mut search = Search {
        adj,
        order: vec![0; n],
        low: vec![0; n],
        stack: Vec::new(),
        blocks: Vec::new(),
        next: 0,
    };
    for a in 0..n {
        if search.order[a] == 0 {
            search.visit(a, usize::MAX);
        }
    }
    search.blocks
}

/// The Burden matrix without its diagonal.
fn burden_matrix(mol: &Molecule) -> Vec<f64> {
    let n = mol.atom_count();
    let mut out = vec![0.001; n * n];
    for (_, bond) in mol.bonds() {
        let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        let mut w = bond_order(bond.order) / 10.0;
        if mol.degree(bond.atom1) == 1 || mol.degree(bond.atom2) == 1 {
            w += 0.01;
        }
        out[a * n + b] = w;
        out[b * n + a] = w;
    }
    out
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    let mol = ctx.heavy;
    let n = mol.atom_count();
    let usable = ctx.connected && n > 0;
    set_attributes(
        out,
        "A",
        usable.then(|| attributes(mol, &adjacency_matrix(mol))),
        false,
    );
    set_attributes(
        out,
        "D",
        usable.then(|| attributes(mol, &distance_matrix(mol))),
        false,
    );
    let detour = usable.then(|| detour_matrix(mol)).flatten();
    set_attributes(out, "Dt", detour.as_ref().map(|m| attributes(mol, m)), true);
    out.set(
        "DetourIndex",
        detour
            .as_ref()
            .map_or(f64::NAN, |m| (0.5 * m.iter().sum::<f64>()).trunc()),
    );
    let carbon = chematic_smiles::parse("C").expect("methane");
    for name in BARYSZ_PROPERTIES {
        let c = property(&carbon, name).map_or(f64::NAN, |v| v[0]);
        let matrix = usable
            .then(|| property(mol, name))
            .flatten()
            .and_then(|p| barysz_matrix(mol, &p, c));
        set_attributes(
            out,
            &format!("Dz{name}"),
            matrix.map(|m| attributes(mol, &m)),
            true,
        );
    }
    let burden = burden_matrix(mol);
    for (name, _) in PROPERTIES {
        let eigen = usable.then(|| property(mol, name)).flatten().map(|p| {
            let mut m = burden.clone();
            for (i, &v) in p.iter().enumerate() {
                m[i * n + i] = v;
            }
            symmetric_eigen(&m, n).0
        });
        out.set(
            &format!("BCUT{name}-1h"),
            eigen.as_ref().map_or(f64::NAN, |e| e[n - 1]),
        );
        out.set(
            &format!("BCUT{name}-1l"),
            eigen.as_ref().map_or(f64::NAN, |e| e[0]),
        );
    }
}
