use super::*;
/// Read a Q-Chem log as JSON: every Standard Nuclear Orientation frame (Å)
/// with its SCF energy (Hartree), charge and multiplicity.
#[wasm_bindgen]
pub fn parse_qchem_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::QchemLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::QchemLimits::default()
    };
    let output = chematic_mol::parse_qchem_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
