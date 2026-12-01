use super::*;
/// Read a Jaguar log as JSON: input, symmetrized, step and final geometries with
/// SCF energies, LMP2 energies, charge, multiplicity.
#[wasm_bindgen]
pub fn parse_jaguar_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::JaguarLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::JaguarLimits::default()
    };
    let output = chematic_mol::parse_jaguar_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
