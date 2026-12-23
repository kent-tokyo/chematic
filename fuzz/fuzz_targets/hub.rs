#![no_main]

//! The conversion hub: the first line names the input format, the rest is the
//! file. Every registered reader is reachable; whatever reads is written back
//! in the common output formats.

use chematic_mol::hub::{HubOptions, hub_format, hub_read_bytes, hub_write_bytes};
use libfuzzer_sys::fuzz_target;

const OUTPUTS: &[&str] = &["mol", "smi", "cml", "mol2", "cdxml", "pdb", "ket", "cif"];

fuzz_target!(|data: &[u8]| {
    let Some(newline) = data.iter().position(|&b| b == b'\n') else {
        return;
    };
    let Ok(format) = std::str::from_utf8(&data[..newline]) else {
        return;
    };
    if !hub_format(format).is_some_and(|f| f.read) {
        return;
    }
    let body = &data[newline + 1..];
    let options = HubOptions::default();
    if let Ok(structures) = hub_read_bytes(format, body, &options) {
        let output = OUTPUTS[body.len() % OUTPUTS.len()];
        let _ = hub_write_bytes(output, &structures, &options);
    }
});
