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
}

fn load(path: &Path) -> Result<chematic_sds::StructuredDocument, String> {
    let file = (path.as_os_str() != "-").then(|| path.to_path_buf());
    let input = super::read_limited_input(file.as_ref(), super::MAX_INPUT_BYTES)?;
    chematic_sds::StructuredDocument::from_json(&input).map_err(|e| e.to_string())
}

pub(super) fn run(o: Options) -> Result<(), String> {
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
