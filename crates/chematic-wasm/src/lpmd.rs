use super::*;
use crate::bounded_record::{failure, to_bounded_json};
fn limits() -> chematic_mol::LpmdParseLimits {
    chematic_mol::LpmdParseLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..Default::default()
    }
}
fn json<T: serde::Serialize>(value: &T) -> Result<String, JsValue> {
    to_bounded_json("LPMD JSON", value)
}
/// Read geometry as editable JSON, with raw decimal fields, all frames and column order.
#[wasm_bindgen]
pub fn parse_lpmd_json(text: &str) -> Result<String, JsValue> {
    json(&chematic_mol::parse_lpmd_with_limits(text, &limits()).map_err(failure)?)
}
/// Write current fields without rescaling; unknown or duplicate keys refuse.
#[wasm_bindgen]
pub fn write_lpmd_from_json(text: &str) -> Result<String, JsValue> {
    let r = chematic_mol::parse_lpmd_json(text, &limits()).map_err(failure)?;
    chematic_mol::write_lpmd_with_limits(&r, &limits()).map_err(failure)
}
/// Explicit checked binary64 Angstrom positions; raw parse/write is independent.
#[wasm_bindgen]
pub fn lpmd_positions_angstrom_json(text: &str) -> Result<String, JsValue> {
    let r = chematic_mol::parse_lpmd_json(text, &limits()).map_err(failure)?;
    json(
        &r.positions_angstrom_with_limits(&limits())
            .map_err(failure)?,
    )
}
