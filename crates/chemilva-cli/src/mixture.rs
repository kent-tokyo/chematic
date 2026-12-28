use chemilva_regulatory::{
    Date,
    mixture::{Mixture, RuleSet},
};
use clap::Args;
use std::path::PathBuf;
#[derive(Args, Debug)]
pub struct Options {
    /// Sourced mixture JSON, or - for stdin. Decimal percent values are strings.
    input: PathBuf,
    #[arg(long)]
    as_of: Date,
    /// Reviewed local rule set. Default: verified JP PRTR/SDS product rules.
    #[arg(long)]
    rules: Option<PathBuf>,
}
pub fn run(o: Options) -> Result<(), String> {
    let path = (o.input.as_os_str() != "-").then_some(&o.input);
    let m = Mixture::from_json(&crate::read_limited_input(path, crate::MAX_INPUT_BYTES)?)
        .map_err(|e| e.to_string())?;
    let rules = if let Some(p) = o.rules {
        RuleSet::from_json(&crate::read_limited_input(
            Some(&p),
            crate::MAX_INPUT_BYTES,
        )?)
        .map_err(|e| e.to_string())?
    } else {
        RuleSet::japan_prtr().map_err(|e| e.to_string())?
    };
    let r = rules.evaluate(&m, &o.as_of).map_err(|e| e.to_string())?;
    crate::write_output(
        None,
        &serde_json::to_string_pretty(&r).map_err(|e| e.to_string())?,
    )
}
