//! Recall and speed of `CountSketchIndex` against an exact scan.
//!
//! `cargo run --release -p chematic-fp --example count_sketch_recall -- molecules.smi`
//!
//! Each line starts with a SMILES. About 200 of them are used as queries, and
//! the query itself is not counted as its own neighbour.

use std::error::Error;
use std::time::Instant;

use chematic_fp::{CountSketchIndex, morgan_fp_counts, sorted_counts};

fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: count_sketch_recall FILE")?;
    let library: Vec<Vec<(u64, u32)>> = std::fs::read_to_string(path)?
        .lines()
        .filter_map(|line| line.split_whitespace().next())
        .filter_map(|smiles| chematic_smiles::parse(smiles).ok())
        .map(|mol| sorted_counts(&morgan_fp_counts(&mol, 2)))
        .collect();
    let queries: Vec<usize> = (0..library.len())
        .step_by((library.len() / 200).max(1))
        .collect();

    for dim in [256, 512, 1024] {
        let mut index = CountSketchIndex::new(dim);
        for counts in &library {
            index.push(counts.clone());
        }
        for k in [10, 100] {
            // One more than asked, to drop the query itself.
            let search = |q: usize, shortlist: usize| {
                let mut found = index.search(&library[q], k + 1, shortlist);
                found.retain(|&(i, _)| i != q);
                found.truncate(k);
                found
            };
            let start = Instant::now();
            let exact: Vec<_> = queries.iter().map(|&q| search(q, index.len())).collect();
            let exact_time = start.elapsed();

            for shortlist in [5 * k, 10 * k] {
                let start = Instant::now();
                let found: Vec<_> = queries.iter().map(|&q| search(q, shortlist)).collect();
                let time = start.elapsed();

                let (mut hits, mut all) = (0, 0);
                for (approximate, truth) in found.iter().zip(&exact) {
                    // Ties with the last exact neighbour count as found.
                    let last = truth.last().map_or(0.0, |&(_, score)| score);
                    hits += approximate.iter().filter(|&&(_, s)| s >= last).count();
                    all += truth.len();
                }
                println!(
                    "dim {dim:>5}  k {k:>3}  shortlist {shortlist:>4}  recall {:.4}  speedup {:.1}x",
                    hits as f64 / all as f64,
                    exact_time.as_secs_f64() / time.as_secs_f64()
                );
            }
        }
    }
    Ok(())
}
