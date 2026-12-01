use crate::{WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use wasm_bindgen::prelude::*;

/// Read a bounded Cartesian Jaguar input as JSON.
#[wasm_bindgen]
pub fn parse_jaguar_input_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("Jaguar input limit exceeded"));
    }
    let record = chematic_mol::parse_jaguar_input(text).map_err(|e| JsValue::from_str(&e))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("Jaguar atom limit exceeded"));
    }
    let out = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Jaguar output limit exceeded"));
    }
    Ok(out)
}
/// Write a bounded Cartesian Jaguar input from JSON.
#[wasm_bindgen]
pub fn write_jaguar_input_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("Jaguar input limit exceeded"));
    }
    let record: chematic_mol::JaguarInput =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("Jaguar atom limit exceeded"));
    }
    let out = chematic_mol::write_jaguar_input(&record).map_err(|e| JsValue::from_str(&e))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Jaguar output limit exceeded"));
    }
    Ok(out)
}
