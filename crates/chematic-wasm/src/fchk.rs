use super::*;
use crate::bounded_record::{failure, to_bounded_json};
fn limits() -> chematic_mol::FchkLimits {
    chematic_mol::FchkLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        ..Default::default()
    }
}
/// Read a Gaussian formatted checkpoint as editable JSON
/// `{"title", "job_line", "sections": [{"name", "value": {"<Kind>": ...}}]}`;
/// real numbers stay source decimal strings.
#[wasm_bindgen]
pub fn parse_fchk_json(text: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_fchk_with_limits(text, &limits()).map_err(failure)?;
    to_bounded_json("fchk JSON", &record)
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
