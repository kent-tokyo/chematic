use clap::Args;
use std::path::PathBuf;

#[derive(Args, Debug)]
pub struct Options {
    /// Local structured SDS JSON, or - for stdin.
    input: PathBuf,
    /// Emit a schema-checked JSON roundtrip instead of the consistency report.
    #[arg(long)]
    roundtrip: bool,
}

pub fn run(o: Options) -> Result<(), String> {
    let path = (o.input.as_os_str() != "-").then_some(&o.input);
    let input = crate::read_limited_input(path, crate::MAX_INPUT_BYTES)?;
    let d = chemilva_sds::Document::from_json(&input).map_err(|e| e.to_string())?;
    let report = d.validate();
    let text = if o.roundtrip {
        d.to_json().map_err(|e| e.to_string())?
    } else {
        serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?
    };
    crate::write_output(None, &text)?;
    if !o.roundtrip && !report.consistent {
        return Err("SDS consistency errors; inspect JSON report".into());
    }
    Ok(())
}

/// Print the per-area report and return the exit status: 0 passed, 1 failed,
/// 3 needs review or not evaluated. Input and parse errors are `Err` (2).
/// Only the `chemilva` binary offers this; `chematic sds` is unchanged.
pub fn run_detailed(o: Options) -> Result<i32, String> {
    if o.roundtrip {
        return Err("--detailed cannot be combined with --roundtrip".into());
    }
    let path = (o.input.as_os_str() != "-").then_some(&o.input);
    let input = crate::read_limited_input(path, crate::MAX_INPUT_BYTES)?;
    let d = chemilva_sds::Document::from_json(&input).map_err(|e| e.to_string())?;
    let report = d.validate_detailed();
    crate::write_output(
        None,
        &serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?,
    )?;
    Ok(match report.outcome {
        chemilva_sds::Outcome::Passed => 0,
        chemilva_sds::Outcome::Failed => 1,
        _ => 3,
    })
}
