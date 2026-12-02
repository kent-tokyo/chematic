use crate::{WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use wasm_bindgen::prelude::*;

/// Read a bounded Cartesian DALTON input as JSON.
#[wasm_bindgen]
pub fn parse_dalton_input_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("DALTON input limit exceeded"));
    }
    let record = chematic_mol::parse_dalton_input(text).map_err(|e| JsValue::from_str(&e))?;
    if record
        .atom_types
        .iter()
        .map(|g| g.atoms.len())
        .sum::<usize>()
        > WASM_MAX_ATOMS
    {
        return Err(JsValue::from_str("DALTON atom limit exceeded"));
    }
    let out = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("DALTON output limit exceeded"));
    }
    Ok(out)
}
/// Write a bounded Cartesian DALTON input from JSON.
#[wasm_bindgen]
pub fn write_dalton_input_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("DALTON input limit exceeded"));
    }
    let record: chematic_mol::DaltonInput =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if record
        .atom_types
        .iter()
        .map(|g| g.atoms.len())
        .sum::<usize>()
        > WASM_MAX_ATOMS
    {
        return Err(JsValue::from_str("DALTON atom limit exceeded"));
    }
    let out = chematic_mol::write_dalton_input(&record).map_err(|e| JsValue::from_str(&e))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("DALTON output limit exceeded"));
    }
    Ok(out)
}
