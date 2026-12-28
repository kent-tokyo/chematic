//! The `sds`, `ghs`, `regulatory` and `mixture` subcommands, shared by the
//! `chemilva` binary and the `chematic` CLI so both behave identically.
#![forbid(unsafe_code)]

use chemilva_regulatory::Identifier;
use std::{
    fs,
    io::{self, Read, Write},
    path::{Path, PathBuf},
};

pub mod ghs;
#[cfg(feature = "mhlw")]
pub mod mhlw;
pub mod mixture;
pub mod regulatory;
pub mod sds;

const MAX_INPUT_BYTES: usize = 64 * 1024 * 1024;
const MAX_OUTPUT_BYTES: usize = 64 * 1024 * 1024;

fn read_limited_input(path: Option<&Path>, max_input_bytes: usize) -> Result<String, String> {
    let limit = max_input_bytes.saturating_add(1) as u64;
    let mut bytes = Vec::new();
    match path {
        Some(path) => fs::File::open(path)
            .map_err(|e| format!("read {}: {e}", path.display()))?
            .take(limit)
            .read_to_end(&mut bytes),
        None => io::stdin().take(limit).read_to_end(&mut bytes),
    }
    .map_err(|e| format!("read input: {e}"))?;
    if bytes.len() > max_input_bytes {
        return Err(format!(
            "input exceeds --max-input-bytes ({max_input_bytes})"
        ));
    }
    String::from_utf8(bytes).map_err(|e| format!("batch input is not UTF-8: {e}"))
}

/// Read the whole of `path`, or stdin for `-`, within the input limit.
fn read_argument(path: &Path) -> Result<String, String> {
    let file = (path.as_os_str() != "-").then_some(path);
    read_limited_input(file, MAX_INPUT_BYTES)
}

/// Answer one `--cas`/`--name` query, or a JSONL `--input`, on stdout.
fn answer(
    cas: Option<&str>,
    name: Option<&str>,
    input: Option<&Path>,
    lookup: impl Fn(&Identifier) -> Result<serde_json::Value, String>,
) -> Result<(), String> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    if let Some(path) = input {
        let reader: Box<dyn Read> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(fs::File::open(path).map_err(|e| e.to_string())?)
        };
        regulatory::stream(io::BufReader::new(reader), &mut out, lookup)?;
    } else {
        let query = match cas {
            Some(s) => Identifier::Cas(s.into()),
            None => Identifier::Name(name.ok_or("missing query")?.into()),
        };
        serde_json::to_writer(&mut out, &lookup(&query)?).map_err(|e| e.to_string())?;
        writeln!(out).map_err(|e| e.to_string())?;
    }
    out.flush().map_err(|e| e.to_string())
}

fn write_output(path: Option<&PathBuf>, text: &str) -> Result<(), String> {
    if text.len() > MAX_OUTPUT_BYTES {
        return Err(format!(
            "output exceeds maximum size of {MAX_OUTPUT_BYTES} bytes"
        ));
    }
    match path {
        Some(path) => fs::write(path, text).map_err(|e| format!("write {}: {e}", path.display())),
        None => io::stdout()
            .write_all(text.as_bytes())
            .map_err(|e| format!("write stdout: {e}")),
    }
}
