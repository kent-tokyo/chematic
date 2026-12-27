use clap::Args;
use std::path::PathBuf;

#[derive(Args, Debug)]
pub(super) struct Options {
    /// Local structured SDS JSON, or - for stdin.
    input: PathBuf,
    /// Emit a schema-checked JSON roundtrip instead of the consistency report.
    #[arg(long)]
    roundtrip: bool,
}

pub(super) fn run(o: Options) -> Result<(), String> {
    let path = (o.input.as_os_str() != "-").then_some(&o.input);
    let input = super::read_limited_input(path, super::MAX_INPUT_BYTES)?;
    let d = chematic_sds::Document::from_json(&input).map_err(|e| e.to_string())?;
    let report = d.validate();
    let text = if o.roundtrip {
        d.to_json().map_err(|e| e.to_string())?
    } else {
        serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?
    };
    super::write_output(None, &text)?;
    if !o.roundtrip && !report.consistent {
        return Err("SDS consistency errors; inspect JSON report".into());
    }
    Ok(())
}
