use super::*;
/// Read an ADF output as JSON: the ATOMS table, optimization steps, bonding and
/// step energies, charge, multiplicity.
#[wasm_bindgen]
pub fn parse_adf_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::AdfLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::AdfLimits::default()
    };
    let output = chematic_mol::parse_adf_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
