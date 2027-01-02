//! Walk counts, path counts and topological charge indices.

use chematic_core::{AtomIdx, Molecule};

use super::matrices::{adjacency_matrix, bond_order, distance_matrix};
use super::{Context, Values};

const MAX_ORDER: usize = 10;

fn walk_counts(mol: &Molecule, out: &mut Values) {
    let n = mol.atom_count();
    let adj: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            mol.neighbors(AtomIdx(i as u32))
                .map(|(b, _)| b.0 as usize)
                .collect()
        })
        .collect();
    // `power` is A^k, built row by row from A^(k-1).
    let mut power = adjacency_matrix(mol);
    let (mut total, mut total_returning) = (n as f64, n as f64);
    for order in 1..=MAX_ORDER {
        if order > 1 {
            let mut next = vec![0.0; n * n];
            for i in 0..n {
                for (j, row) in adj.iter().enumerate() {
                    next[i * n + j] = row.iter().map(|&k| power[i * n + k]).sum();
                }
            }
            power = next;
        }
        let sum: f64 = power.iter().sum();
        let trace: f64 = (0..n).map(|i| power[i * n + i]).sum();
        let walk = if order == 1 {
            0.5 * sum
        } else {
            (sum + 1.0).ln()
        };
        let returning = (trace + 1.0).ln();
        total += walk;
        total_returning += returning;
        out.set(&format!("MWC{order:02}"), walk);
        if order >= 2 {
            out.set(&format!("SRW{order:02}"), returning);
        }
    }
    out.set("TMWC10", total);
    out.set("TSRW10", total_returning);
}

/// Extends the simple path ending at `at`; counts each path from its lower
/// end atom.
fn extend(
    mol: &Molecule,
    on_path: &mut [bool],
    start: usize,
    at: usize,
    length: usize,
    weight: f64,
    counts: &mut [(u64, f64); MAX_ORDER + 1],
) {
    for (next, bond) in mol.neighbors(AtomIdx(at as u32)) {
        let b = next.0 as usize;
        if on_path[b] {
            continue;
        }
        let weight = weight * bond_order(mol.bond(bond).order);
        if b > start {
            counts[length + 1].0 += 1;
            counts[length + 1].1 += weight;
        }
        if length + 1 < MAX_ORDER {
            on_path[b] = true;
            extend(mol, on_path, start, b, length + 1, weight, counts);
            on_path[b] = false;
        }
    }
}

fn path_counts(mol: &Molecule, out: &mut Values) {
    let n = mol.atom_count();
    let mut counts = [(0u64, 0.0f64); MAX_ORDER + 1];
    let mut on_path = vec![false; n];
    for start in 0..n {
        on_path[start] = true;
        extend(mol, &mut on_path, start, start, 0, 1.0, &mut counts);
        on_path[start] = false;
    }
    let (mut total, mut total_pi) = (n as f64, n as f64);
    for order in 1..=MAX_ORDER {
        let (count, pi) = counts[order];
        total += count as f64;
        total_pi += pi;
        if order >= 2 {
            out.set(&format!("MPC{order}"), count as f64);
        }
        out.set(&format!("piPC{order}"), (pi + 1.0).ln());
    }
    out.set("TMPC10", total);
    out.set("TpiPC10", (total_pi + 1.0).ln());
}

fn topological_charge(mol: &Molecule, out: &mut Values) {
    let n = mol.atom_count();
    let d = distance_matrix(mol);
    let inverse: Vec<f64> = d
        .iter()
        .map(|&x| if x == 0.0 { 0.0 } else { 1.0 / (x * x) })
        .collect();
    // M = A * D^-2, and the charge term matrix M - M^T.
    let mut m = vec![0.0; n * n];
    for i in 0..n {
        for (k, _) in mol.neighbors(AtomIdx(i as u32)) {
            let k = k.0 as usize;
            for j in 0..n {
                m[i * n + j] += inverse[k * n + j];
            }
        }
    }
    // Per distance 1..=10: pairs i > j and the sum of |charge term|.
    let mut pairs = [0u64; MAX_ORDER + 1];
    let mut sums = [0.0f64; MAX_ORDER + 1];
    for i in 0..n {
        for j in 0..i {
            let distance = d[i * n + j];
            if distance <= MAX_ORDER as f64 {
                let k = distance as usize;
                pairs[k] += 1;
                sums[k] += (m[i * n + j] - m[j * n + i]).abs();
            }
        }
    }
    let mut global = 0.0;
    for order in 1..=MAX_ORDER {
        let mean = if pairs[order] == 0 {
            0.0
        } else {
            sums[order] / pairs[order] as f64
        };
        global += mean;
        out.set(&format!("GGI{order}"), sums[order]);
        out.set(&format!("JGI{order}"), mean);
    }
    out.set("JGT10", global);
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    walk_counts(ctx.heavy, out);
    path_counts(ctx.heavy, out);
    topological_charge(ctx.heavy, out);
}
