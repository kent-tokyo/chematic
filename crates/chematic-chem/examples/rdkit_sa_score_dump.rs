//! Dump `rdkit_sa_score` per SMILES (one `smiles<TAB>score` line; `error:`
//! when refused) for `scripts/validation/rdkit_sa_score.py`.
//!
//! ```text
//! cargo run -p chematic-chem --release --features rdkit-sa-score-table \
//!     --example rdkit_sa_score_dump -- corpus.smi > dump.tsv
//! ```

use std::io::{BufRead, Write};

fn main() {
    let path = std::env::args().nth(1).expect("SMILES file");
    let file = std::io::BufReader::new(std::fs::File::open(path).expect("open"));
    let out = std::io::stdout();
    let mut out = out.lock();
    for line in file.lines() {
        let line = line.unwrap();
        let Some(smiles) = line.split_whitespace().next() else {
            continue;
        };
        let Ok(mol) = chematic_smiles::parse(smiles) else {
            continue;
        };
        match chematic_chem::rdkit_sa_score(&mol) {
            Ok(score) => writeln!(out, "{smiles}\t{score:.17}").unwrap(),
            Err(e) => writeln!(out, "{smiles}\terror: {e}").unwrap(),
        }
    }
}
