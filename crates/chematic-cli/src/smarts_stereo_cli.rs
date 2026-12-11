//! `chematic stereo-determination SMARTS FILE`: for each molecule, whether a
//! chiral SMARTS matches every, some or none of its stereoisomers.

use std::path::PathBuf;

use chematic_chem::smarts_stereo::{
    StereoDetermination, StereoDeterminationConfig, stereo_determination,
};

/// Arguments of `chematic stereo-determination`.
#[derive(clap::Args, Debug)]
pub(crate) struct StereoDeterminationArgs {
    /// The SMARTS, matched with chirality.
    pub smarts: String,
    /// Molecules: SMILES (one per line, title after the SMILES) or SDF,
    /// plain or gzip.
    pub input: PathBuf,
    /// Input format: auto (from the file name), smi or sdf.
    #[arg(long, default_value = "auto")]
    pub format: String,
    /// Most stereoisomers checked per molecule; more gives `undetermined`.
    #[arg(long, default_value_t = 1024)]
    pub max_isomers: usize,
    /// Print one JSON line per molecule (the report plus `index` and `title`).
    #[arg(long)]
    pub json: bool,
}

pub(crate) fn run(args: &StereoDeterminationArgs) -> Result<(), String> {
    chematic_smarts::parse_smarts(&args.smarts).map_err(|e| e.to_string())?;
    let config = StereoDeterminationConfig {
        max_isomers: args.max_isomers,
        ..StereoDeterminationConfig::default()
    };
    let mut counts = [0usize; 5];
    let stdout = std::io::stdout();
    let mut out = std::io::BufWriter::new(stdout.lock());
    use std::io::Write;
    crate::smarts_rewrite_cli::for_each_molecule(
        &args.input,
        &args.format,
        |index, title, mol| {
            let Some(mol) = mol else {
                counts[4] += 1;
                if args.json {
                    let _ = writeln!(
                        out,
                        "{}",
                        serde_json::json!({"index": index, "title": title, "error": "record could not be read"})
                    );
                } else {
                    let _ = writeln!(out, "{index}\t{title}\tunreadable");
                }
                return;
            };
            let report = match stereo_determination(&args.smarts, mol, &config) {
                Ok(r) => r,
                Err(e) => unreachable!("SMARTS parsed above: {e}"),
            };
            counts[match report.determination {
                StereoDetermination::AllMatch => 0,
                StereoDetermination::SomeMatch => 1,
                StereoDetermination::NoneMatch => 2,
                _ => 3,
            }] += 1;
            if args.json {
                let mut doc: serde_json::Value =
                    serde_json::from_str(&report.to_json()).unwrap_or_default();
                doc["index"] = index.into();
                doc["title"] = title.into();
                let _ = writeln!(out, "{doc}");
            } else {
                let atoms: Vec<String> =
                    report.deciding_atoms.iter().map(usize::to_string).collect();
                let _ = writeln!(
                    out,
                    "{index}\t{title}\t{}\t{}/{}\t{}",
                    report.determination.as_str(),
                    report.matching,
                    report.isomers,
                    if atoms.is_empty() {
                        report.reason.clone().unwrap_or_default()
                    } else {
                        format!("check atoms {}", atoms.join(","))
                    }
                );
            }
        },
    )?;
    let _ = out.flush();
    eprintln!(
        "all_match {}, some_match {}, none_match {}, undetermined {}, unreadable {}",
        counts[0], counts[1], counts[2], counts[3], counts[4]
    );
    Ok(())
}
