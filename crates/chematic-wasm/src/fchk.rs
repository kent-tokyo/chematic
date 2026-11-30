use super::*;
fn limits() -> chematic_mol::FchkLimits {
    chematic_mol::FchkLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        ..Default::default()
    }
}
fn failure(e: impl core::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}
/// Read a Gaussian formatted checkpoint as editable JSON
/// `{"title", "job_line", "sections": [{"name", "value": {"<Kind>": ...}}]}`;
/// real numbers stay source decimal strings.
#[wasm_bindgen]
pub fn parse_fchk_json(text: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_fchk_with_limits(text, &limits()).map_err(failure)?;
    let json = serde_json::to_string(&record).map_err(failure)?;
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("fchk JSON output limit exceeded"));
    }
    Ok(json)
}
/// Write a record from `parse_fchk_json` in Gaussian's layout.
#[wasm_bindgen]
pub fn write_fchk_from_json(json: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_fchk_json(json, &limits()).map_err(failure)?;
    chematic_mol::write_fchk(&record).map_err(failure)
}
/// Atomic numbers and Angstrom positions of a formatted checkpoint as JSON
/// `{"atomic_numbers": [...], "positions": [[x, y, z], ...]}`.
#[wasm_bindgen]
pub fn fchk_geometry_json(text: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_fchk_with_limits(text, &limits()).map_err(failure)?;
    let geometry = record.geometry().map_err(failure)?;
    let numbers: Vec<u8> = geometry
        .elements
        .iter()
        .map(|e| e.atomic_number())
        .collect();
    Ok(
        serde_json::json!({ "atomic_numbers": numbers, "positions": geometry.positions })
            .to_string(),
    )
}
