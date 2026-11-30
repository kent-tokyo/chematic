use super::*;
/// Read a CASTEP .castep output as JSON: every run and ionic step with cell
/// and positions (Å), energies (eV), forces (eV/Å) and stress (GPa).
#[wasm_bindgen]
pub fn parse_castep_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::CastepLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::CastepLimits::default()
    };
    let output = chematic_mol::parse_castep_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
