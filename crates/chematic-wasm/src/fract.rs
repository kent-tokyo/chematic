use super::*;
use crate::bounded_record::{failure, to_bounded_json};
fn limits() -> chematic_mol::FractParseLimits {
    chematic_mol::FractParseLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..Default::default()
    }
}

/// Read a bounded fract record as editable JSON. All numeric fields are strings
/// retaining nominal precision and optional opaque uncertainty digits.
#[wasm_bindgen]
pub fn parse_fract_json(text: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_fract_with_limits(text, &limits()).map_err(failure)?;
    to_bounded_json("fract JSON", &record)
}
/// Serialize validated edited fields; duplicate/unknown JSON keys refuse.
#[wasm_bindgen]
pub fn write_fract_from_json(json: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_fract_json(json, &limits()).map_err(failure)?;
    chematic_mol::write_fract_with_limits(&record, &limits()).map_err(failure)
}
