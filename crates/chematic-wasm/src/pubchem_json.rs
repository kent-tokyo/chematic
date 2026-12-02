//! PubChem compound JSON, bounded for browser use.
use super::*;

/// Read PubChem compound JSON (`PC_Compounds`) as a JSON array: per
/// compound its atoms, bonds, total charge, conformers, source object and
/// `smiles`.
#[wasm_bindgen]
pub fn parse_pubchem_json_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::PubchemJsonLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..Default::default()
    };
    let compounds = chematic_mol::parse_pubchem_json_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let json: Vec<serde_json::Value> = compounds.iter().map(|c| c.to_json()).collect();
    let out = serde_json::Value::Array(json).to_string();
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("PubChem JSON output limit exceeded"));
    }
    Ok(out)
}

/// Write PubChem compound records from JSON, retaining source metadata.
#[wasm_bindgen]
pub fn write_pubchem_json_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("PubChem JSON input limit exceeded"));
    }
    let compounds: Vec<chematic_mol::PubchemCompound> =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if compounds.iter().any(|c| c.atoms.len() > WASM_MAX_ATOMS) {
        return Err(JsValue::from_str("PubChem JSON atom limit exceeded"));
    }
    let out = chematic_mol::write_pubchem_json(&compounds)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("PubChem JSON output limit exceeded"));
    }
    Ok(out)
}
