use chematic_regulatory::{
    Date,
    mixture::{Mixture, RuleSet},
};
use clap::Args;
use std::path::PathBuf;
#[derive(Args, Debug)]
pub(super) struct Options {
    /// Sourced mixture JSON, or - for stdin. Decimal percent values are strings.
    input: PathBuf,
    #[arg(long)]
    as_of: Date,
    /// Reviewed local rule set. Default: verified JP PRTR/SDS product rules.
    #[arg(long)]
    rules: Option<PathBuf>,
}
pub(super) fn run(o: Options) -> Result<(), String> {
    let path = (o.input.as_os_str() != "-").then_some(&o.input);
    let m = Mixture::from_json(&super::read_limited_input(path, super::MAX_INPUT_BYTES)?)
        .map_err(|e| e.to_string())?;
    let rules = if let Some(p) = o.rules {
        RuleSet::from_json(&super::read_limited_input(
            Some(&p),
            super::MAX_INPUT_BYTES,
        )?)
        .map_err(|e| e.to_string())?
    } else {
        RuleSet::japan_prtr().map_err(|e| e.to_string())?
    };
    let r = rules.evaluate(&m, &o.as_of).map_err(|e| e.to_string())?;
    super::write_output(
        None,
        &serde_json::to_string_pretty(&r).map_err(|e| e.to_string())?,
    )
}
