use super::*;
/// Read a GAMESS (US) or Firefly log as JSON: atoms, charge, multiplicity,
/// every geometry-search frame (Å) and every final SCF energy (Hartree).
#[wasm_bindgen]
pub fn parse_gamess_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::GamessLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::GamessLimits::default()
    };
    let output = chematic_mol::parse_gamess_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
