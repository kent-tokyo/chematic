use super::*;
use crate::bounded_record::{failure, to_bounded_json};
fn limits() -> chematic_mol::XsfLimits {
    chematic_mol::XsfLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..Default::default()
    }
}
/// Read an XCrySDen XSF/AXSF file as editable JSON; numbers stay source
/// decimal strings.
#[wasm_bindgen]
pub fn parse_xsf_json(text: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_xsf_with_limits(text, &limits()).map_err(failure)?;
    to_bounded_json("XSF JSON", &record)
}
/// Write a record from `parse_xsf_json`.
#[wasm_bindgen]
pub fn write_xsf_from_json(json: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_xsf_json(json, &limits()).map_err(failure)?;
    chematic_mol::write_xsf(&record).map_err(failure)
}
/// One frame's numbers as JSON
/// `{"atomic_numbers", "positions", "cell", "forces"}` (Å).
#[wasm_bindgen]
pub fn xsf_frame_geometry_json(text: &str, frame: usize) -> Result<String, JsValue> {
    let record = chematic_mol::parse_xsf_with_limits(text, &limits()).map_err(failure)?;
    let geometry = record.frame_geometry(frame).map_err(failure)?;
    let numbers: Vec<u8> = geometry
        .elements
        .iter()
        .map(|e| e.atomic_number())
        .collect();
    Ok(serde_json::json!({
        "atomic_numbers": numbers,
        "positions": geometry.positions,
        "cell": geometry.cell,
        "forces": geometry.forces,
    })
    .to_string())
}
