use super::*;
/// Read a Quantum ESPRESSO pw.x output as JSON: every configuration of
/// every run with cell (Å), energy (Ry), forces (Ry/bohr), stress (Ry/bohr³).
#[wasm_bindgen]
pub fn parse_pwscf_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::PwscfLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::PwscfLimits::default()
    };
    let output = chematic_mol::parse_pwscf_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
