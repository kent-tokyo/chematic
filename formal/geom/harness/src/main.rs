//! Exports Rust 3D results for the Lean checker in `../lean`.
//!
//! ```text
//! geom-diff-harness rmsd <seed> <count>          # random clouds, planted fits
//! geom-diff-harness rmsd-smiles <limit> <file>... # two conformers per molecule
//! geom-diff-harness smooth <seed> <count>        # triangle smoothing, dyadic bounds
//! geom-diff-harness periodic <seed> <count>      # periodic neighbors, minimum images
//! geom-diff-harness mmff-smiles <limit> <file>... # MMFF94 pair terms, energy, gradient
//! geom-diff-harness angle-smiles <limit> <file>... # MMFF94 angle and torsion terms
//! geom-diff-harness chiral-smiles <limit> <file>... # R/S, E/Z before and after a motion
//! ```
//!
//! Output formats are documented in `../lean/Main.lean`.

mod angles;
mod chiral;
mod mmff;
mod periodic;
mod rmsd;
mod smooth;

use std::io::{BufWriter, Write};

/// Small deterministic PRNG (SplitMix64) so runs are reproducible without deps.
pub(crate) struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next() % n }
    }
    /// Uniform integer in `-r..=r`.
    pub fn int(&mut self, r: i64) -> i64 {
        self.below(2 * r as u64 + 1) as i64 - r
    }
    pub fn chance(&mut self, num: u64, den: u64) -> bool {
        self.below(den) < num
    }
}

fn read_smiles(files: &[String]) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for file in files {
        let Ok(text) = std::fs::read_to_string(file) else {
            continue;
        };
        let name = std::path::Path::new(file)
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default();
        for (line_no, line) in text.lines().enumerate() {
            if let Some(smi) = line.split_whitespace().next() {
                out.push((format!("{name}:{}", line_no + 1), smi.to_string()));
            }
        }
    }
    out
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let stdout = std::io::stdout();
    let mut out = BufWriter::new(stdout.lock());
    let seed: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
    let count: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(1000);
    match args.get(1).map(String::as_str) {
        Some("rmsd") => rmsd::run(&mut out, seed, count)?,
        Some("smooth") => smooth::run(&mut out, seed, count)?,
        Some("periodic") => periodic::run(&mut out, seed, count)?,
        Some("rmsd-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(200);
            rmsd::run_smiles(&mut out, limit, &read_smiles(&args[3..]))?
        }
        Some("chiral-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(40);
            chiral::run_smiles(&mut out, limit, &read_smiles(&args[3..]))?
        }
        Some("angle-smiles") => {
            let limit: usize = args
                .get(2)
                .and_then(|s| s.parse().ok())
                .expect("angle-smiles <limit> <file>...");
            angles::run_smiles(&mut out, limit, &read_smiles(&args[3..]))?
        }
        Some("mmff-smiles") => {
            let limit: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(30);
            mmff::run_smiles(&mut out, limit, &read_smiles(&args[3..]))?
        }
        _ => {
            eprintln!(
                "usage: geom-diff-harness rmsd|smooth <seed> <count> | rmsd-smiles|mmff-smiles|angle-smiles|chiral-smiles <limit> <file>..."
            );
            std::process::exit(2);
        }
    }
    out.flush()
}
