use chematic_regulatory::{Catalog, Date, Identifier};
use clap::{ArgGroup, Args};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read, Write},
    path::PathBuf,
};

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("query").required(true).args(["cas", "name", "input"])))]
pub(super) struct Options {
    #[arg(long)]
    cas: Option<String>,
    /// Japanese source substance or legal designation name; no fuzzy inference.
    #[arg(long)]
    name: Option<String>,
    /// JSONL queries {"cas":"71-43-2"} or {"name":"ベンゼン"}; - for stdin.
    #[arg(long)]
    input: Option<PathBuf>,
    /// Explicit date, YYYY-MM-DD; no implicit use of today's list for other dates.
    #[arg(long)]
    as_of: Date,
    #[arg(long, default_value = "JP")]
    jurisdiction: String,
    /// Caller-supplied local JSON snapshot, instead of the bundled edition.
    #[arg(long)]
    snapshot: Option<PathBuf>,
}

pub(super) fn run(o: Options) -> Result<(), String> {
    let owned;
    let catalog = if let Some(path) = o.snapshot {
        let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        owned = Catalog::from_json(&text).map_err(|e| e.to_string())?;
        &owned
    } else {
        Catalog::japan().map_err(|e| e.to_string())?
    };
    let mut out = io::BufWriter::new(io::stdout().lock());
    if let Some(path) = o.input {
        let reader: Box<dyn Read> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).map_err(|e| e.to_string())?)
        };
        stream(
            BufReader::new(reader),
            &mut out,
            catalog,
            &o.jurisdiction,
            &o.as_of,
        )?;
    } else {
        let query = if let Some(cas) = o.cas {
            Identifier::Cas(cas)
        } else {
            Identifier::Name(o.name.ok_or("missing query")?)
        };
        let r = catalog
            .lookup(&query, &o.jurisdiction, &o.as_of)
            .map_err(|e| e.to_string())?;
        serde_json::to_writer(&mut out, &r).map_err(|e| e.to_string())?;
        writeln!(out).map_err(|e| e.to_string())?;
    }
    out.flush().map_err(|e| e.to_string())
}

fn stream(
    mut input: impl BufRead,
    mut out: impl Write,
    c: &Catalog,
    jp: &str,
    day: &Date,
) -> Result<(), String> {
    const MAX_LINE: u64 = 1024 * 1024;
    let mut line_number = 0;
    loop {
        let mut line = String::new();
        let n = input
            .by_ref()
            .take(MAX_LINE + 1)
            .read_line(&mut line)
            .map_err(|e| e.to_string())?;
        if n == 0 {
            return Ok(());
        }
        line_number += 1;
        if n as u64 > MAX_LINE {
            return Err(format!("line {line_number} exceeds 1 MiB"));
        }
        // One result or explicit error per physical input line, even blank lines.
        let r = serde_json::from_str::<Identifier>(&line)
            .map_err(|e| e.to_string())
            .and_then(|q| c.lookup(&q, jp, day).map_err(|e| e.to_string()));
        let value = match r {
            Ok(r) => serde_json::json!({"line": line_number, "result": r}),
            Err(e) => serde_json::json!({"line": line_number, "error": e}),
        };
        serde_json::to_writer(&mut out, &value).map_err(|e| e.to_string())?;
        writeln!(out).map_err(|e| e.to_string())?;
    }
}
