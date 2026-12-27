use chematic_regulatory::{
    Catalog, Date, Identifier,
    registry::{Law, Registry},
};
use clap::{ArgGroup, Args};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read, Write},
    path::PathBuf,
};

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("query").required(true).args(["cas", "name", "input", "code"])))]
pub(super) struct Options {
    #[arg(long)]
    cas: Option<String>,
    /// Exact source identifier (EC, CLP index, KE, accession, serial, etc.).
    #[arg(long, requires_all = ["namespace", "law"])]
    code: Option<String>,
    #[arg(long, requires = "code")]
    namespace: Option<String>,
    /// Japanese source substance or legal designation name; no fuzzy inference.
    #[arg(long)]
    name: Option<String>,
    /// JSONL queries {"cas":"71-43-2"} or {"name":"ベンゼン"}; - for stdin.
    #[arg(long)]
    input: Option<PathBuf>,
    /// Explicit date, YYYY-MM-DD; no implicit use of today's list for other dates.
    #[arg(long)]
    as_of: Date,
    /// Defaults to JP for the original screen; otherwise inferred from --law.
    #[arg(long)]
    jurisdiction: Option<String>,
    /// Caller-supplied local JSON snapshot, instead of the bundled edition.
    #[arg(long)]
    snapshot: Option<PathBuf>,
    /// A versioned source regime; omit for the original JP 化管法 screen.
    #[arg(long, conflicts_with = "snapshot")]
    law: Option<String>,
    /// Local JSON array of v2 regulatory snapshots; requires --law.
    #[arg(long, requires = "law", conflicts_with = "snapshot")]
    registry: Option<PathBuf>,
}

pub(super) fn run(o: Options) -> Result<(), String> {
    if let Some(law) = &o.law {
        let law: Law = serde_json::from_value(serde_json::json!(law)).map_err(|e| e.to_string())?;
        if o.jurisdiction
            .as_deref()
            .is_some_and(|jp| jp != law.jurisdiction())
        {
            return Err("--jurisdiction conflicts with --law".into());
        }
        let owned;
        let registry = if let Some(path) = &o.registry {
            let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
            owned = Registry::from_json(&text).map_err(|e| e.to_string())?;
            &owned
        } else {
            Registry::japan().map_err(|e| e.to_string())?
        };
        if let Some(code) = &o.code {
            let r = registry
                .lookup_code(
                    o.namespace.as_deref().ok_or("missing --namespace")?,
                    code,
                    law,
                    &o.as_of,
                )
                .map_err(|e| e.to_string())?;
            return super::write_output(
                None,
                &serde_json::to_string_pretty(&r).map_err(|e| e.to_string())?,
            );
        }
        return execute(&o, |q| {
            let r = registry
                .lookup(q, law, &o.as_of)
                .map_err(|e| e.to_string())?;
            serde_json::to_value(r).map_err(|e| e.to_string())
        });
    }
    let owned;
    let catalog = if let Some(path) = &o.snapshot {
        let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
        owned = Catalog::from_json(&text).map_err(|e| e.to_string())?;
        &owned
    } else {
        Catalog::japan().map_err(|e| e.to_string())?
    };
    execute(&o, |q| {
        let r = catalog
            .lookup(q, o.jurisdiction.as_deref().unwrap_or("JP"), &o.as_of)
            .map_err(|e| e.to_string())?;
        serde_json::to_value(r).map_err(|e| e.to_string())
    })
}

fn execute(
    o: &Options,
    lookup: impl Fn(&Identifier) -> Result<serde_json::Value, String>,
) -> Result<(), String> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    if let Some(path) = &o.input {
        let reader: Box<dyn Read> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).map_err(|e| e.to_string())?)
        };
        stream(BufReader::new(reader), &mut out, lookup)?;
    } else {
        let query = if let Some(cas) = &o.cas {
            Identifier::Cas(cas.clone())
        } else {
            Identifier::Name(o.name.clone().ok_or("missing query")?)
        };
        let r = lookup(&query)?;
        serde_json::to_writer(&mut out, &r).map_err(|e| e.to_string())?;
        writeln!(out).map_err(|e| e.to_string())?;
    }
    out.flush().map_err(|e| e.to_string())
}

pub(super) fn stream(
    mut input: impl BufRead,
    mut out: impl Write,
    lookup: impl Fn(&Identifier) -> Result<serde_json::Value, String>,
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
            .and_then(|q| lookup(&q));
        let value = match r {
            Ok(r) => serde_json::json!({"line": line_number, "result": r}),
            Err(e) => serde_json::json!({"line": line_number, "error": e}),
        };
        serde_json::to_writer(&mut out, &value).map_err(|e| e.to_string())?;
        writeln!(out).map_err(|e| e.to_string())?;
    }
}
