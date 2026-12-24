//! Print the parse trees of each name on stdin, for comparison with OPSIN.
//! With `--components`, apply the component generator to each tree first.

use std::io::{BufRead, Write};

use chematic_iupac::opsin::tree::NodeId;
use chematic_iupac::opsin::{component_generator, parser};

fn main() -> std::io::Result<()> {
    let components = std::env::args().any(|a| a == "--components");
    let out = std::io::stdout().lock();
    let mut out = std::io::BufWriter::new(out);
    for line in std::io::stdin().lock().lines() {
        let line = line?;
        match parser::parse(&line) {
            Ok(mut trees) => {
                let mut text = String::new();
                for (i, tree) in trees.iter_mut().enumerate() {
                    if i > 0 {
                        text.push('\t');
                    }
                    if components && component_generator::process_parse(tree).is_err() {
                        text.push_str("ERR");
                    } else {
                        tree.dump(NodeId::ROOT, &mut text);
                    }
                }
                writeln!(out, "{text}")?;
            }
            Err(_) => writeln!(out, "ERR")?,
        }
    }
    out.flush()
}
