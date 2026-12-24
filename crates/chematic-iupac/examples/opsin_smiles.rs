//! Describe the fragment of each `SMILES<tab>labels` line on stdin.

use std::io::{BufRead, Write};

fn main() -> std::io::Result<()> {
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    for line in std::io::stdin().lock().lines() {
        let line = line?;
        let (smiles, labels) = line.split_once('\t').unwrap_or((&line, "none"));
        writeln!(
            out,
            "{}",
            chematic_iupac::opsin::dump_smiles(smiles, labels)
        )?;
    }
    out.flush()
}
