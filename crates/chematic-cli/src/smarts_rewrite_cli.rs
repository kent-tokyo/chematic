//! `chematic smarts-diff OLD NEW FILE`: which molecules of a file a SMARTS
//! rewrite gains and loses, with the smallest of each explained.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use chematic_smarts::{ExplainConfig, MatchConfig, RewriteConfig, SmartsRewrite};

/// Arguments of `chematic smarts-diff`.
#[derive(clap::Args, Debug)]
pub(crate) struct SmartsDiffArgs {
    /// The SMARTS before the rewrite.
    pub old: String,
    /// The SMARTS after the rewrite.
    pub new: String,
    /// Molecules: SMILES (one per line, title after the SMILES) or SDF,
    /// plain or gzip.
    pub input: PathBuf,
    /// Input format: auto (from the file name), smi or sdf.
    #[arg(long, default_value = "auto")]
    pub format: String,
    /// Examples explained per direction (smallest first).
    #[arg(long, default_value_t = 1)]
    pub examples: usize,
    /// Match stereo in the queries. This is the default.
    #[arg(long, conflicts_with = "ignore_stereo")]
    pub use_chirality: bool,
    /// Ignore stereo in the queries.
    #[arg(long)]
    pub ignore_stereo: bool,
    /// Print the report as JSON.
    #[arg(long)]
    pub json: bool,
}

fn io_fail(message: String) -> ! {
    eprintln!("chematic: {message}");
    std::process::exit(3);
}

fn is_sdf(format: &str, path: &Path) -> Result<bool, String> {
    match format.to_ascii_lowercase().as_str() {
        "sdf" | "sd" | "mol" => Ok(true),
        "smi" | "smiles" => Ok(false),
        "auto" => {
            let name = path.to_string_lossy().to_ascii_lowercase();
            let name = name.strip_suffix(".gz").unwrap_or(&name);
            Ok([".sdf", ".sd", ".mol"].iter().any(|e| name.ends_with(e)))
        }
        other => Err(format!("unknown --format {other} (auto, smi or sdf)")),
    }
}

/// Molecules read: (index, title) of the examples' records and the indices
/// of records that could not be read.
#[derive(Default)]
struct Read {
    titles: Vec<(usize, String)>,
    unreadable: Vec<usize>,
}

fn open(path: &Path) -> Box<dyn BufRead> {
    let file = File::open(path).unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    let input = chematic_mol::SdfInput::new(file, chematic_mol::SdfCompression::Auto)
        .unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
    Box::new(BufReader::new(input))
}

/// Call `f(index, title, molecule)` for every record of a SMILES or SDF
/// file (plain or gzip); `None` for a record that could not be read.
pub(crate) fn for_each_molecule(
    path: &Path,
    format: &str,
    mut f: impl FnMut(usize, &str, Option<&chematic_core::Molecule>),
) -> Result<(), String> {
    if is_sdf(format, path)? {
        let limits = chematic_mol::SdfParseLimits {
            max_input_bytes: usize::MAX,
            max_records: usize::MAX,
            ..Default::default()
        };
        let reader = chematic_mol::SdfFileReader::with_limits(open(path), limits);
        for (index, record) in reader.enumerate() {
            match record {
                Ok(r) => f(index, r.meta.name.trim(), Some(&r.mol)),
                Err(chematic_mol::MolParseError::Io(e)) => {
                    io_fail(format!("{}: {e}", path.display()))
                }
                Err(_) => f(index, "", None),
            }
        }
    } else {
        let mut index = 0;
        for line in open(path).lines() {
            let line = line.unwrap_or_else(|e| io_fail(format!("{}: {e}", path.display())));
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let (smiles, title) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
            let mol = crate::parse_cli_smiles(smiles).ok();
            f(index, title.trim(), mol.as_ref());
            index += 1;
        }
    }
    Ok(())
}

fn scan(args: &SmartsDiffArgs, rewrite: &mut SmartsRewrite) -> Result<Read, String> {
    let mut read = Read::default();
    for_each_molecule(&args.input, &args.format, |index, title, mol| match mol {
        Some(mol) => {
            rewrite.add(index, mol);
            read.titles.push((index, title.to_string()));
        }
        None => read.unreadable.push(index),
    })?;
    Ok(read)
}

pub(crate) fn run(args: &SmartsDiffArgs) -> Result<(), String> {
    let config = RewriteConfig {
        explain: ExplainConfig {
            match_config: MatchConfig {
                use_chirality: !args.ignore_stereo,
                ..MatchConfig::default()
            },
            ..ExplainConfig::default()
        },
        max_examples: args.examples,
    };
    let mut rewrite =
        SmartsRewrite::new(&args.old, &args.new, config).map_err(|e| e.to_string())?;
    let read = scan(args, &mut rewrite)?;
    let report = rewrite.finish();
    let title = |i: usize| {
        read.titles
            .binary_search_by_key(&i, |(k, _)| *k)
            .map(|k| read.titles[k].1.as_str())
            .unwrap_or("")
    };
    let examples = report
        .gained_examples
        .iter()
        .chain(&report.lost_examples)
        .map(|e| e.index);
    if args.json {
        let mut doc: serde_json::Value =
            serde_json::from_str(&report.to_json()).map_err(|e| e.to_string())?;
        doc["input"] = args.input.display().to_string().into();
        doc["unreadable"] = read.unreadable.clone().into();
        doc["titles"] = examples
            .map(|i| (i.to_string(), serde_json::Value::from(title(i))))
            .collect::<serde_json::Map<_, _>>()
            .into();
        println!("{doc}");
    } else {
        print!("{}", report.summary());
        for i in examples {
            let t = title(i);
            if !t.is_empty() {
                println!("molecule {i}: {t}");
            }
        }
        if !read.unreadable.is_empty() {
            println!(
                "{} record(s) could not be read and were skipped (first: {}).",
                read.unreadable.len(),
                read.unreadable[0]
            );
        }
    }
    if !report.same() {
        std::process::exit(1);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_are_chosen_from_the_name_or_the_option() {
        let p = Path::new("set.sdf.gz");
        assert!(is_sdf("auto", p).unwrap());
        assert!(!is_sdf("auto", Path::new("set.smi")).unwrap());
        assert!(is_sdf("SDF", Path::new("x")).unwrap());
        assert!(!is_sdf("smiles", p).unwrap());
        assert!(is_sdf("cml", p).is_err());
    }
}
