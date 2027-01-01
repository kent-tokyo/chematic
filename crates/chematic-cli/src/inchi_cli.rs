//! `chematic inchi FILE`: the Standard InChI of each Mol block, as drawn.

use std::path::PathBuf;

/// Arguments of `chematic inchi`.
#[derive(clap::Args, Debug)]
pub(crate) struct Args {
    /// A Mol file (V2000 or V3000) or an SDF file.
    pub input: PathBuf,
    /// Also print the graph and positions results, as
    /// `record, drawing, graph, positions, same|differs`.
    #[arg(long)]
    pub compare: bool,
}

/// The Mol blocks of a Mol or SDF file, up to and including `M  END`.
#[cfg(feature = "native-inchi")]
fn blocks(text: &str) -> impl Iterator<Item = String> + '_ {
    let mut lines = text.lines();
    std::iter::from_fn(move || {
        let mut block = String::new();
        for line in lines.by_ref() {
            if block.is_empty() && line == "$$$$" {
                continue;
            }
            block.push_str(line);
            block.push('\n');
            if line.starts_with("M  END") {
                // Skip the SD data of this record.
                for data in lines.by_ref() {
                    if data == "$$$$" {
                        break;
                    }
                }
                return Some(block);
            }
        }
        (!block.trim().is_empty()).then_some(block)
    })
}

#[cfg(feature = "native-inchi")]
pub(crate) fn run(args: &Args) -> Result<(), String> {
    use chematic_mol::drawing_inchi::{inchi_path_report, standard_inchi_from_mol_block};

    let text = std::fs::read_to_string(&args.input)
        .map_err(|e| format!("{}: {e}", args.input.display()))?;
    let shown = |r: Result<String, String>| r.unwrap_or_else(|e| format!("ERROR {e}"));
    let mut failed = 0usize;
    for (index, block) in blocks(&text).enumerate() {
        let record = index + 1;
        if args.compare {
            let report = inchi_path_report(&block);
            failed += usize::from(report.drawing.is_err());
            let same = if report.differs() { "differs" } else { "same" };
            println!(
                "{record}\t{}\t{}\t{}\t{same}",
                shown(report.drawing),
                shown(report.graph),
                shown(report.positions)
            );
        } else {
            let result = standard_inchi_from_mol_block(&block);
            failed += usize::from(result.is_err());
            println!("{record}\t{}", shown(result));
        }
    }
    if failed > 0 {
        return Err(format!("{failed} record(s) could not be converted"));
    }
    Ok(())
}

#[cfg(not(feature = "native-inchi"))]
pub(crate) fn run(_args: &Args) -> Result<(), String> {
    Err("chematic inchi requires the native-inchi feature".to_string())
}
