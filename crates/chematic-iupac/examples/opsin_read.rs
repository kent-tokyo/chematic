//! Names on stdin to SMILES, for comparison with OPSIN.

use std::io::{BufRead, Write};

fn main() {
    let out = std::io::stdout();
    let mut out = out.lock();
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let result = std::panic::catch_unwind(|| chematic_iupac::opsin::read(&line));
        let text = match result {
            Ok(Ok(r)) => format!(
                "OK\t{}\t{}",
                chematic_smiles::canonical_smiles(&r.molecule),
                u8::from(r.stereo_ignored)
            ),
            Ok(Err(e)) => format!("ERR\t{e}"),
            Err(_) => "PANIC".to_string(),
        };
        let _ = writeln!(out, "{text}");
    }
}
