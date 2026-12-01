//! CSSR files as editable JSON, bounded for browser use.
use super::*;

fn failure(e: impl core::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}

/// Read a CSSR file as editable JSON (plus `atomic_numbers`).
#[wasm_bindgen]
pub fn parse_cssr_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::CssrLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
    };
    let record = chematic_mol::parse_cssr_with_limits(text, &limits).map_err(failure)?;
    let json = record.to_json().to_string();
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CSSR JSON output limit exceeded"));
    }
    Ok(json)
}

/// Write a record from `parse_cssr_json`.
#[wasm_bindgen]
pub fn write_cssr_from_json(json: &str) -> Result<String, JsValue> {
    if json.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("CSSR JSON input limit exceeded"));
    }
    let record = chematic_mol::CssrRecord::from_json(json).map_err(failure)?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("CSSR atom count exceeds limit"));
    }
    let out = chematic_mol::write_cssr(&record).map_err(failure)?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CSSR output limit exceeded"));
    }
    Ok(out)
}
