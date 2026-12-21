//! Size-bounded JSON adapters shared by the simple record-format exports.
//!
//! Each export checks the input size, parses or deserializes a record, caps
//! its atom count and caps the output size, with `"<label> ... limit
//! exceeded"` messages. The checks run in that order for every format.

use crate::{WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use serde::{Serialize, de::DeserializeOwned};
use std::fmt::Display;
use wasm_bindgen::JsValue;

fn check_input(label: &str, text: &str) -> Result<(), JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str(&format!("{label} input limit exceeded")));
    }
    Ok(())
}

fn check_atoms(label: &str, atoms: usize) -> Result<(), JsValue> {
    if atoms > WASM_MAX_ATOMS {
        return Err(JsValue::from_str(&format!("{label} atom limit exceeded")));
    }
    Ok(())
}

pub(crate) fn failure(e: impl Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}

/// Serialize `value` and cap the output size.
pub(crate) fn to_bounded_json<T: Serialize>(label: &str, value: &T) -> Result<String, JsValue> {
    let out = serde_json::to_string(value).map_err(failure)?;
    check_output(label, out)
}

fn check_output(label: &str, out: String) -> Result<String, JsValue> {
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str(&format!("{label} output limit exceeded")));
    }
    Ok(out)
}

/// Parse format text with `parse` and return the record as JSON.
pub(crate) fn read_json<T: Serialize, E: Display>(
    label: &str,
    text: &str,
    parse: impl FnOnce(&str) -> Result<T, E>,
    atoms: impl FnOnce(&T) -> usize,
) -> Result<String, JsValue> {
    check_input(label, text)?;
    let record = parse(text).map_err(failure)?;
    check_atoms(label, atoms(&record))?;
    to_bounded_json(label, &record)
}

/// Deserialize a JSON record and write it as format text with `write`.
pub(crate) fn write_json<T: DeserializeOwned, E: Display>(
    label: &str,
    text: &str,
    write: impl FnOnce(&T) -> Result<String, E>,
    atoms: impl FnOnce(&T) -> usize,
) -> Result<String, JsValue> {
    check_input(label, text)?;
    let record: T = serde_json::from_str(text).map_err(failure)?;
    check_atoms(label, atoms(&record))?;
    let out = write(&record).map_err(failure)?;
    check_output(label, out)
}
