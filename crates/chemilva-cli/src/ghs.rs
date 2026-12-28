use chemilva_ghs::{Catalog, Date, Identifier};
use clap::{ArgGroup, Args};
use std::path::PathBuf;

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("ghs_query").required(true).args(["cas", "name", "input"])))]
pub struct Options {
    #[arg(long)]
    cas: Option<String>,
    #[arg(long)]
    name: Option<String>,
    /// JSONL queries, - for stdin. Preserves per-line errors.
    #[arg(long)]
    input: Option<PathBuf>,
    #[arg(long)]
    as_of: Date,
    #[arg(long, default_value = "JP")]
    jurisdiction: String,
    /// Explicit local JSON array of source datasets; no remote access.
    #[arg(long)]
    catalog: PathBuf,
}

pub fn run(o: Options) -> Result<(), String> {
    let catalog =
        Catalog::from_json(&std::fs::read_to_string(&o.catalog).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let lookup = |q: &Identifier| {
        let r = catalog
            .lookup(q, &o.jurisdiction, &o.as_of)
            .map_err(|e| e.to_string())?;
        serde_json::to_value(r).map_err(|e| e.to_string())
    };
    crate::answer(
        o.cas.as_deref(),
        o.name.as_deref(),
        o.input.as_deref(),
        lookup,
    )
}
