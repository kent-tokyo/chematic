use crate::{WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use wasm_bindgen::prelude::*;

/// Parse a bounded FPS fingerprint file into a JSON document.
#[wasm_bindgen]
pub fn parse_fps_document_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("FPS input limit exceeded"));
    }
    let doc = chematic_fp::parse_fps_document(text).map_err(|e| JsValue::from_str(&e))?;
    let json = serde_json::to_string(&doc).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("FPS output limit exceeded"));
    }
    Ok(json)
}

/// Validate and write an FPS fingerprint document from JSON.
#[wasm_bindgen]
pub fn write_fps_document_json(json: &str) -> Result<String, JsValue> {
    if json.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("FPS input limit exceeded"));
    }
    let doc: chematic_fp::FpsDocument =
        serde_json::from_str(json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let output = chematic_fp::write_fps_document(&doc).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("FPS output limit exceeded"));
    }
    Ok(output)
}
