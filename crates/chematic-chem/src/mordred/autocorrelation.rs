//! ATS, AATS, ATSC, AATSC, MATS and GATS over the hydrogen-explicit graph.

use chematic_core::{AtomIdx, Molecule};

use super::properties::{PROPERTIES, property};
use super::{Context, Values};

const MAX_DISTANCE: usize = 8;

/// Atom pairs `(i, j)`, `i < j`, at each topological distance 0..=8.
fn pairs_by_distance(mol: &Molecule) -> Vec<Vec<(u32, u32)>> {
    let n = mol.atom_count();
    let mut pairs = vec![Vec::new(); MAX_DISTANCE + 1];
    let mut dist = vec![usize::MAX; n];
    let mut queue = Vec::with_capacity(n);
    for start in 0..n {
        dist.fill(usize::MAX);
        queue.clear();
        dist[start] = 0;
        queue.push(start);
        let mut head = 0;
        while head < queue.len() {
            let a = queue[head];
            head += 1;
            if dist[a] == MAX_DISTANCE {
                continue;
            }
            for (next, _) in mol.neighbors(AtomIdx(a as u32)) {
                let b = next.0 as usize;
                if dist[b] == usize::MAX {
                    dist[b] = dist[a] + 1;
                    queue.push(b);
                    if b > start {
                        pairs[dist[b]].push((start as u32, b as u32));
                    }
                }
            }
        }
    }
    pairs
}

fn ratio(n: f64, d: f64) -> f64 {
    if d == 0.0 { f64::NAN } else { n / d }
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    let full = &ctx.full;
    let atoms = full.atom_count();
    let pairs = pairs_by_distance(full);
    for (name, charge) in PROPERTIES {
        let w = property(full, name);
        let centred = w.as_ref().map(|w| {
            let mean = w.iter().sum::<f64>() / atoms as f64;
            w.iter().map(|x| x - mean).collect::<Vec<f64>>()
        });
        let centred_sq: f64 = centred
            .as_ref()
            .map_or(f64::NAN, |c| c.iter().map(|x| x * x).sum());
        for d in 0..=MAX_DISTANCE {
            // Number of unordered pairs at distance d (atoms at distance 0).
            let gsum = if d == 0 { atoms } else { pairs[d].len() } as f64;
            let product = |v: &Vec<f64>| -> f64 {
                if d == 0 {
                    v.iter().map(|x| x * x).sum()
                } else {
                    pairs[d]
                        .iter()
                        .map(|&(i, j)| v[i as usize] * v[j as usize])
                        .sum()
                }
            };
            if !charge {
                let ats = w.as_ref().map_or(f64::NAN, product);
                out.set(&format!("ATS{d}{name}"), ats);
                out.set(&format!("AATS{d}{name}"), ratio(ats, gsum));
            }
            let atsc = centred.as_ref().map_or(f64::NAN, product);
            let aatsc = ratio(atsc, gsum);
            out.set(&format!("ATSC{d}{name}"), atsc);
            out.set(&format!("AATSC{d}{name}"), aatsc);
            if d == 0 {
                continue;
            }
            out.set(
                &format!("MATS{d}{name}"),
                ratio(atoms as f64 * aatsc, centred_sq),
            );
            let geary = match &w {
                Some(w) if atoms > 1 => {
                    let n: f64 = pairs[d]
                        .iter()
                        .map(|&(i, j)| (w[i as usize] - w[j as usize]).powi(2))
                        .sum();
                    // Both orders of each pair, over 4 gsum.
                    let numerator = ratio(2.0 * n, 4.0 * gsum);
                    ratio(numerator, centred_sq / (atoms - 1) as f64)
                }
                _ => f64::NAN,
            };
            out.set(&format!("GATS{d}{name}"), geary);
        }
    }
}
