use crate::{WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use wasm_bindgen::prelude::*;

/// Read a one-step CML Reaction with graph-only molecular components.
#[wasm_bindgen]
pub fn parse_cml_reaction_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("CML reaction input limit exceeded"));
    }
    let doc = chematic_mol::parse_cml_reaction(text).map_err(|e| JsValue::from_str(&e))?;
    let json = serde_json::to_string(&doc).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CML reaction output limit exceeded"));
    }
    Ok(json)
}

/// Write a graph-only one-step CML Reaction.
#[wasm_bindgen]
pub fn write_cml_reaction_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("CML reaction input limit exceeded"));
    }
    let doc: chematic_rxn::ReactionDocument =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let output = chematic_mol::write_cml_reaction(&doc).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CML reaction output limit exceeded"));
    }
    Ok(output)
}

/// Read a one-step CML reaction with atom-ordered 2D and/or 3D coordinates.
#[wasm_bindgen]
pub fn parse_cml_reaction_geometry_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("CML reaction input limit exceeded"));
    }
    let doc = chematic_mol::parse_cml_reaction_geometry(text).map_err(|e| JsValue::from_str(&e))?;
    let json = serde_json::to_string(&doc).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CML reaction output limit exceeded"));
    }
    Ok(json)
}

/// Write a one-step CML reaction with atom-ordered 2D and/or 3D coordinates.
#[wasm_bindgen]
pub fn write_cml_reaction_geometry_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("CML reaction input limit exceeded"));
    }
    let doc: chematic_mol::CmlReactionDocument =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let output =
        chematic_mol::write_cml_reaction_geometry(&doc).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CML reaction output limit exceeded"));
    }
    Ok(output)
}

/// Write a graph-only CML reaction with direct molecule list children.
#[wasm_bindgen]
pub fn write_cml_reaction_direct_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("CML reaction input limit exceeded"));
    }
    let doc: chematic_rxn::ReactionDocument =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let output =
        chematic_mol::write_cml_reaction_direct(&doc).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CML reaction output limit exceeded"));
    }
    Ok(output)
}

/// Write a rich CML reaction with direct molecule list children.
#[wasm_bindgen]
pub fn write_cml_reaction_geometry_direct_json(text: &str) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("CML reaction input limit exceeded"));
    }
    let doc: chematic_mol::CmlReactionDocument =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let output = chematic_mol::write_cml_reaction_geometry_direct(&doc)
        .map_err(|e| JsValue::from_str(&e))?;
    if output.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("CML reaction output limit exceeded"));
    }
    Ok(output)
}
