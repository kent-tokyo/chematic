use crate::{MolHandle, bounded_json_string, enforce_wasm_input_len};
use wasm_bindgen::prelude::*;

fn parse(text: &str) -> Result<chematic_mol::CcdComponent, JsValue> {
    enforce_wasm_input_len("CCD text", text)?;
    chematic_mol::parse_ccd_component(text).map_err(|e| JsValue::from_str(&e.to_string()))
}
/// One CCD template including source IDs, charges, explicit bonds, optional
/// coordinates and unassigned stereo labels. No atom_site bond perception.
#[wasm_bindgen]
pub fn parse_ccd_json(text: &str) -> Result<String, JsValue> {
    bounded_json_string(&parse(text)?)
}
/// Project explicit CCD topology. Unassigned stereo annotations require
/// explicit loss consent; coordinates remain in parse_ccd_json's record.
#[wasm_bindgen]
pub fn mol_from_ccd(text: &str, allow_stereo_loss: bool) -> Result<MolHandle, JsValue> {
    let inner = parse(text)?
        .to_molecule(allow_stereo_loss)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(MolHandle {
        inner: inner.into(),
    })
}

/// CCD molecule with stereochemistry. `mode` is `coordinates`,
/// `coordinates_checked`, `declared` or `strict_consensus`; `coordinates` is
/// `ideal` or `model`. Returns JSON with `smiles` and `checks`.
#[wasm_bindgen]
pub fn ccd_stereo_json(text: &str, mode: &str, coordinates: &str) -> Result<String, JsValue> {
    let fail = |e: chematic_mol::CcdError| JsValue::from_str(&e.to_string());
    let result = parse(text)?
        .to_molecule_with_stereo(
            mode.parse().map_err(fail)?,
            coordinates.parse().map_err(fail)?,
        )
        .map_err(fail)?;
    let checks: Vec<serde_json::Value> = result
        .checks
        .iter()
        .map(|c| {
            serde_json::json!({
                "atom_ids": c.atom_ids,
                "declared": c.declared,
                "assigned": c.assigned,
                "status": c.status.as_str(),
            })
        })
        .collect();
    bounded_json_string(&serde_json::json!({
        "smiles": chematic_smiles::write(&result.molecule),
        "checks": checks,
    }))
}
