use crate::{WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use wasm_bindgen::prelude::*;

/// Read an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
#[wasm_bindgen]
pub fn parse_mdff_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("MDFF input limit exceeded"));
    }
    let record = chematic_mol::parse_mdff(text).map_err(|e| JsValue::from_str(&e))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MDFF atom limit exceeded"));
    }
    serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Write an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
#[wasm_bindgen]
pub fn write_mdff_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("MDFF JSON limit exceeded"));
    }
    let record: chematic_mol::MdffRecord =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MDFF atom limit exceeded"));
    }
    let result = chematic_mol::write_mdff(&record).map_err(|e| JsValue::from_str(&e))?;
    if result.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MDFF output limit exceeded"));
    }
    Ok(result)
}
