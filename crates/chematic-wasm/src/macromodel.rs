use crate::{WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use wasm_bindgen::prelude::*;

/// Read a bounded MacroModel record as JSON.
#[wasm_bindgen]
pub fn parse_macromodel_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("MacroModel input limit exceeded"));
    }
    let record = chematic_mol::parse_macromodel(text).map_err(|e| JsValue::from_str(&e))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MacroModel atom limit exceeded"));
    }
    let out = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MacroModel output limit exceeded"));
    }
    Ok(out)
}
/// Write a bounded MacroModel record from JSON.
#[wasm_bindgen]
pub fn write_macromodel_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("MacroModel input limit exceeded"));
    }
    let record: chematic_mol::MacroModelRecord =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MacroModel atom limit exceeded"));
    }
    let out = chematic_mol::write_macromodel(&record).map_err(|e| JsValue::from_str(&e))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MacroModel output limit exceeded"));
    }
    Ok(out)
}
