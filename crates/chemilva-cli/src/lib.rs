//! The `sds`, `ghs`, `regulatory` and `mixture` subcommands, shared by the
//! `chemilva` binary and the `chematic` CLI so both behave identically.
#![forbid(unsafe_code)]

use std::{
    fs,
    io::{self, Read, Write},
    path::PathBuf,
};

pub mod ghs;
#[cfg(feature = "hs")]
pub mod hs;
#[cfg(feature = "mhlw")]
pub mod mhlw;
pub mod mixture;
pub mod regulatory;
pub mod sds;

const MAX_INPUT_BYTES: usize = 64 * 1024 * 1024;
const MAX_OUTPUT_BYTES: usize = 64 * 1024 * 1024;

fn read_limited_input(path: Option<&PathBuf>, max_input_bytes: usize) -> Result<String, String> {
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
