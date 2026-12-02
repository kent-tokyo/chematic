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
    let out = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MDFF output limit exceeded"));
    }
    Ok(out)
}

/// Read geometry and optional IONS.POT as JSON.
#[wasm_bindgen]
pub fn parse_mdff_with_ions_json(text: &str, ions: Option<String>) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES
        || ions
            .as_ref()
            .is_some_and(|v| v.len() > WASM_MAX_INPUT_BYTES)
    {
        return Err(JsValue::from_str("MDFF input limit exceeded"));
    }
    let record = chematic_mol::parse_mdff_with_ions(text, ions.as_deref())
        .map_err(|e| JsValue::from_str(&e))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MDFF atom limit exceeded"));
    }
    let out = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MDFF output limit exceeded"));
    }
    Ok(out)
}

/// Write geometry and optional IONS.POT from a JSON record.
#[wasm_bindgen]
pub fn write_mdff_with_ions_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("MDFF JSON limit exceeded"));
    }
    let record: chematic_mol::MdffRecord =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MDFF atom limit exceeded"));
    }
    let pair = chematic_mol::write_mdff_with_ions(&record).map_err(|e| JsValue::from_str(&e))?;
    let out = serde_json::to_string(&pair).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MDFF output limit exceeded"));
    }
    Ok(out)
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

/// Read MDFF with opaque type labels and an optional IONS.POT companion.
#[wasm_bindgen]
pub fn parse_mdff_labeled_with_ions_json(
    text: &str,
    ions: Option<String>,
) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES
        || ions
            .as_ref()
            .is_some_and(|s| s.len() > WASM_MAX_INPUT_BYTES)
    {
        return Err(JsValue::from_str("MDFF input limit exceeded"));
    }
    let record = chematic_mol::parse_mdff_labeled_with_ions(text, ions.as_deref())
        .map_err(|e| JsValue::from_str(&e))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MDFF atom limit exceeded"));
    }
    let out = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MDFF output limit exceeded"));
    }
    Ok(out)
}

/// Write labeled MDFF geometry and its optional companion from JSON.
#[wasm_bindgen]
pub fn write_mdff_labeled_with_ions_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("MDFF JSON limit exceeded"));
    }
    let record: chematic_mol::MdffLabeledRecord =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if record.atoms.len() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("MDFF atom limit exceeded"));
    }
    let pair =
        chematic_mol::write_mdff_labeled_with_ions(&record).map_err(|e| JsValue::from_str(&e))?;
    let out = serde_json::to_string(&pair).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("MDFF output limit exceeded"));
    }
    Ok(out)
}
