use super::*;
fn limits() -> chematic_mol::ShelxLimits {
    chematic_mol::ShelxLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
    }
}
fn failure(e: impl core::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}
/// Read a SHELX .ins/.res file as JSON: cell, LATT, SYMM, SFAC, FVAR,
/// atoms and Q peaks as coded.
#[wasm_bindgen]
pub fn parse_shelx_json(text: &str) -> Result<String, JsValue> {
    let doc = chematic_mol::parse_shelx_with_limits(text, &limits()).map_err(failure)?;
    Ok(doc.to_json().to_string())
}
/// Decoded asymmetric unit as JSON: names, atomic numbers, fractional and
/// Cartesian (Å) positions, occupancies, lattice.
#[wasm_bindgen]
pub fn shelx_geometry_json(text: &str) -> Result<String, JsValue> {
    let doc = chematic_mol::parse_shelx_with_limits(text, &limits()).map_err(failure)?;
    Ok(doc.geometry_json().map_err(failure)?.to_string())
}
