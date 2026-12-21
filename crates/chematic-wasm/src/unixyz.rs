use super::*;
use crate::bounded_record::{failure, to_bounded_json};
fn limits() -> chematic_mol::UnixyzParseLimits {
    chematic_mol::UnixyzParseLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..Default::default()
    }
}

/// Read a bounded UniChem XYZ record as editable JSON. Coordinate fields are decimal strings
/// retaining precision and signed zero in Angstrom.
#[wasm_bindgen]
pub fn parse_unixyz_json(text: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_unixyz_with_limits(text, &limits()).map_err(failure)?;
    to_bounded_json("unixyz JSON", &record)
}
/// Serialize validated edited fields; duplicate/unknown JSON keys refuse.
#[wasm_bindgen]
pub fn write_unixyz_from_json(json: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_unixyz_json(json, &limits()).map_err(failure)?;
    chematic_mol::write_unixyz_with_limits(&record, &limits()).map_err(failure)
}
