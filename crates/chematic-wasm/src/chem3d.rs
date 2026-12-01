//! Chem3D Cartesian files as editable JSON, bounded for browser use.
use super::*;

fn failure(e: impl core::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}

/// Read a Chem3D Cartesian file as editable JSON (plus `atomic_numbers`).
#[wasm_bindgen]
pub fn parse_chem3d_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::Chem3dLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
    };
    let record = chematic_mol::parse_chem3d_with_limits(text, &limits).map_err(failure)?;
    let json = record.to_json().to_string();
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str(
            "Chem3D Cartesian JSON output limit exceeded",
        ));
    }
    Ok(json)
}

/// Write a record from `parse_chem3d_json`.
#[wasm_bindgen]
pub fn write_chem3d_from_json(json: &str) -> Result<String, JsValue> {
    if json.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str(
            "Chem3D Cartesian JSON input limit exceeded",
        ));
    }
    let record = chematic_mol::Chem3dRecord::from_json(json).map_err(failure)?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str(
            "Chem3D Cartesian atom count exceeds limit",
        ));
    }
    let out = chematic_mol::write_chem3d(&record).map_err(failure)?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Chem3D Cartesian output limit exceeded"));
    }
    Ok(out)
}
