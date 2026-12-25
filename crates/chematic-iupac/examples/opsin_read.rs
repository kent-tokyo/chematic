//! Names on stdin to SMILES, for comparison with OPSIN.

use std::io::{BufRead, Write};

fn main() {
    let out = std::io::stdout();
    let mut out = out.lock();
    let read = if std::env::args().any(|a| a == "--lenient") {
        chematic_iupac::opsin::read_lenient
    } else {
        chematic_iupac::opsin::read
    };
    for line in std::io::stdin().lock().lines().map_while(Result::ok) {
        let result = std::panic::catch_unwind(|| read(&line));
        let text = match result {
            Ok(Ok(r)) => format!(
                "OK\t{}\t{}",
                chematic_smiles::canonical_smiles(&r.molecule),
                r.warnings.len()
            ),
            Ok(Err(e)) => format!("ERR\t{e}"),
            Err(_) => "PANIC".to_string(),
        };
        let _ = writeln!(out, "{text}");
    }
}
