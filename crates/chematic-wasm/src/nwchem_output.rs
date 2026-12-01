use super::*;
/// Read an NWChem log as JSON: every geometry table (Å) with its SCF/DFT
/// energy, total energies, energy-gradient tables, charge, multiplicity.
#[wasm_bindgen]
pub fn parse_nwchem_output_json(text: &str) -> Result<String, JsValue> {
    let limits = chematic_mol::NwchemOutputLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        ..chematic_mol::NwchemOutputLimits::default()
    };
    let output = chematic_mol::parse_nwchem_output_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(output.to_json().to_string())
}
