use super::*;
/// Read a Molpro output as JSON: ATOMIC COORDINATES and optimization geometries,
/// every `!` energy line, charge, multiplicity.
#[wasm_bindgen]
pub fn parse_molpro_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::MolproLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::MolproLimits::default()
    };
    let output = chematic_mol::parse_molpro_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
