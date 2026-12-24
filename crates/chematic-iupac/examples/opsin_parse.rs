//! Print the parse trees of each name on stdin, for comparison with OPSIN.

use std::io::{BufRead, Write};

fn main() -> std::io::Result<()> {
    let out = std::io::stdout().lock();
    let mut out = std::io::BufWriter::new(out);
    for line in std::io::stdin().lock().lines() {
        let line = line?;
        match chematic_iupac::opsin::parser::parse(&line) {
            Ok(trees) => {
                let mut text = String::new();
                for (i, tree) in trees.iter().enumerate() {
                    if i > 0 {
                        text.push('\t');
                    }
                    tree.dump(chematic_iupac::opsin::tree::NodeId::ROOT, &mut text);
                }
                writeln!(out, "{text}")?;
            }
            Err(_) => writeln!(out, "ERR")?,
        }
    }
    out.flush()
}
