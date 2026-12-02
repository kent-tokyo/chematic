use crate::{WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use wasm_bindgen::prelude::*;

/// Read PubChem XML structural projections as JSON, retaining the source XML.
#[wasm_bindgen]
pub fn parse_pubchem_xml_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("PubChem XML input limit exceeded"));
    }
    let doc = chematic_mol::parse_pubchem_xml(text).map_err(|e| JsValue::from_str(&e))?;
    if doc.compounds.iter().map(|c| c.atoms.len()).sum::<usize>() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("PubChem XML atom limit exceeded"));
    }
    let out = serde_json::to_string(&doc).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("PubChem XML output limit exceeded"));
    }
    Ok(out)
}

/// Apply coordinate edits to the preserved PubChem XML source.
#[wasm_bindgen]
pub fn write_pubchem_xml_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("PubChem XML input limit exceeded"));
    }
    let doc: chematic_mol::PubchemXmlDocument =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if doc.compounds.iter().map(|c| c.atoms.len()).sum::<usize>() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("PubChem XML atom limit exceeded"));
    }
    let output = chematic_mol::write_pubchem_xml(&doc).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("PubChem XML output limit exceeded"));
    }
    Ok(output)
}
