//! Biosym CAR files as editable JSON, bounded for browser use.
use super::*;

fn failure(e: impl core::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}

/// Read a Biosym CAR file as editable JSON (plus `atomic_numbers`).
#[wasm_bindgen]
pub fn parse_biosym_car_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::BiosymCarLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
    };
    let record = chematic_mol::parse_biosym_car_with_limits(text, &limits).map_err(failure)?;
    let json = record.to_json().to_string();
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Biosym CAR JSON output limit exceeded"));
    }
    Ok(json)
}

/// Write a record from `parse_biosym_car_json`.
#[wasm_bindgen]
pub fn write_biosym_car_from_json(json: &str) -> Result<String, JsValue> {
    if json.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("Biosym CAR JSON input limit exceeded"));
    }
    let record = chematic_mol::BiosymCarRecord::from_json(json).map_err(failure)?;
    if record.molecules.iter().map(Vec::len).sum::<usize>() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("Biosym CAR atom count exceeds limit"));
    }
    let out = chematic_mol::write_biosym_car(&record).map_err(failure)?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Biosym CAR output limit exceeded"));
    }
    Ok(out)
}
