use clap::Args;
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
pub(super) struct Options {
    /// Local structured SDS JSON, or - for stdin.
    input: PathBuf,
    /// Emit a schema-checked JSON roundtrip instead of the consistency report.
    #[arg(long, conflicts_with_all = ["compare", "strict"])]
    roundtrip: bool,
    /// Newer revision of the input document; emit the differences.
    #[arg(long, conflicts_with = "strict")]
    compare: Option<PathBuf>,
    /// Exit unsuccessfully unless every check passed.
    #[arg(long)]
    strict: bool,
    /// Check identities and screen the components against the Japanese lists.
    #[arg(long, requires = "as_of", conflicts_with_all = ["roundtrip", "compare", "strict", "impact"])]
    screen: bool,
    /// Date for --screen, YYYY-MM-DD.
    #[arg(long, requires = "screen")]
    as_of: Option<String>,
    /// Previous and current registry snapshot files. The input is then JSONL,
    /// one document per line.
    #[arg(long, num_args = 2, value_names = ["PREVIOUS", "CURRENT"],
          conflicts_with_all = ["roundtrip", "compare", "strict"])]
    impact: Option<Vec<PathBuf>>,
    /// The input is MHLW SDS exchange-format JSON. Prints the document; what
    /// was kept only as text, or assumed, goes to standard error.
    #[arg(long, conflicts_with_all = ["roundtrip", "compare", "strict", "screen", "impact"])]
    from_mhlw: bool,
    /// Source record (JSON file) of the MHLW data, for --from-mhlw.
    #[arg(long, requires = "from_mhlw")]
    source: Option<PathBuf>,
    /// Write the document as MHLW exchange-format JSON. What the format cannot
    /// carry goes to standard error.
    #[arg(long, conflicts_with_all = ["roundtrip", "compare", "strict", "screen", "impact", "from_mhlw"])]
    to_mhlw: bool,
}

fn load(path: &Path) -> Result<chematic_sds::StructuredDocument, String> {
    chematic_sds::StructuredDocument::from_json(&read(path)?).map_err(|e| e.to_string())
}

fn read(path: &Path) -> Result<String, String> {
    let file = (path.as_os_str() != "-").then(|| path.to_path_buf());
    super::read_limited_input(file.as_ref(), super::MAX_INPUT_BYTES)
}

/// One JSON line per affected component or unreadable document, after the list
/// of changes. Documents are processed one at a time.
fn impact(input: &Path, previous: &Path, current: &Path) -> Result<(), String> {
    use std::io::{BufRead, BufReader, Write};
    let changes = chematic_sds::RuleChanges::from_json(&read(previous)?, &read(current)?)
        .map_err(|e| e.to_string())?;
    let reader: Box<dyn BufRead> = if input.as_os_str() == "-" {
        Box::new(BufReader::new(std::io::stdin()))
    } else {
        let file = std::fs::File::open(input).map_err(|e| e.to_string())?;
        Box::new(BufReader::new(file))
    };
    let mut out = std::io::stdout().lock();
    let head = serde_json::json!({"changes": changes.changes, "manual": changes.manual});
    writeln!(out, "{head}").map_err(|e| e.to_string())?;
    let mut failed = false;
    for (index, line) in reader.lines().enumerate() {
        let line = line.map_err(|e| e.to_string())?;
        if line.trim().is_empty() {
            continue;
        }
        let rows = match chematic_sds::StructuredDocument::from_json(&line) {
            Ok(document) => serde_json::to_value(changes.affects(&document)),
            Err(e) => {
                failed = true;
                Ok(serde_json::json!([{"error": e.to_string()}]))
            }
        };
        for row in rows
            .map_err(|e| e.to_string())?
            .as_array()
            .into_iter()
            .flatten()
        {
            let row = serde_json::json!({"line": index + 1, "result": row});
            writeln!(out, "{row}").map_err(|e| e.to_string())?;
        }
    }
    if failed {
        return Err("some SDS lines could not be read; see the output".into());
    }
    Ok(())
}

fn from_mhlw(input: &Path, source: Option<&Path>) -> Result<(), String> {
    let source = source
        .map(|p| serde_json::from_str(&read(p)?).map_err(|e| e.to_string()))
        .transpose()?;
    let found = chematic_sds::from_mhlw(&read(input)?, source).map_err(|e| e.to_string())?;
    let report = serde_json::json!({"text_only": found.text_only, "assumed": found.assumed});
    eprintln!("{report}");
    let document = found.document.to_json().map_err(|e| e.to_string())?;
    super::write_output(None, &document)
}

fn to_mhlw(input: &Path) -> Result<(), String> {
    let written = chematic_sds::to_mhlw(&load(input)?).map_err(|e| e.to_string())?;
    let report = serde_json::json!({"not_written": written.not_written});
    eprintln!("{report}");
    super::write_output(None, &written.json)
}

pub(super) fn run(o: Options) -> Result<(), String> {
    if let Some([previous, current]) = o.impact.as_deref() {
        return impact(&o.input, previous, current);
    }
    if o.screen {
        let as_of = o.as_of.as_deref().unwrap_or_default();
        let text = chematic_sds::screen_json(&read(&o.input)?, as_of).map_err(|e| e.to_string())?;
        return super::write_output(None, &text);
    }
    if o.from_mhlw {
        return from_mhlw(&o.input, o.source.as_deref());
    }
    if o.to_mhlw {
        return to_mhlw(&o.input);
    }
    let d = load(&o.input)?;
    if o.roundtrip {
        return super::write_output(None, &d.to_json().map_err(|e| e.to_string())?);
    }
    if let Some(newer) = &o.compare {
        let diff = chematic_sds::compare_structured(&d, &load(newer)?);
        let text = serde_json::to_string_pretty(&diff).map_err(|e| e.to_string())?;
        return super::write_output(None, &text);
    }
    let review = d.review();
    let text = serde_json::to_string_pretty(&review).map_err(|e| e.to_string())?;
    super::write_output(None, &text)?;
    if !review.report.consistent {
        return Err("SDS consistency errors; inspect JSON report".into());
    }
    if o.strict && review.status != chematic_sds::CheckStatus::Passed {
        return Err("SDS checks did not all pass; inspect JSON report".into());
    }
    Ok(())
}
