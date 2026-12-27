use chematic_ghs::{Catalog, Date, Identifier};
use clap::{ArgGroup, Args};
use std::{
    fs::File,
    io::{self, BufReader, Read, Write},
    path::PathBuf,
};

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("ghs_query").required(true).args(["cas", "name", "input"])))]
pub(super) struct Options {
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

pub(super) fn run(o: Options) -> Result<(), String> {
    let catalog =
        Catalog::from_json(&std::fs::read_to_string(&o.catalog).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    let lookup = |q: &Identifier| {
        let r = catalog
            .lookup(q, &o.jurisdiction, &o.as_of)
            .map_err(|e| e.to_string())?;
        serde_json::to_value(r).map_err(|e| e.to_string())
    };
    let mut out = io::BufWriter::new(io::stdout().lock());
    if let Some(path) = o.input {
        let input: Box<dyn Read> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).map_err(|e| e.to_string())?)
        };
        super::regulatory_cli::stream(BufReader::new(input), &mut out, lookup)?;
    } else {
        let query = match o.cas {
            Some(s) => Identifier::Cas(s),
            None => Identifier::Name(o.name.ok_or("missing query")?),
        };
        serde_json::to_writer(&mut out, &lookup(&query)?).map_err(|e| e.to_string())?;
        writeln!(out).map_err(|e| e.to_string())?;
    }
    out.flush().map_err(|e| e.to_string())
}
