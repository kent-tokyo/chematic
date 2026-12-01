use wasm_bindgen::prelude::*;

/// Write Q-Chem input from a JSON record containing Cartesian atoms and REM lines.
#[wasm_bindgen]
pub fn qchem_input_from_json(json: &str) -> Result<String, JsValue> {
    if json.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("Q-Chem input JSON exceeds input limit"));
    }
    let input: chematic_mol::QchemInput =
        serde_json::from_str(json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if input.atoms.len() > crate::WASM_MAX_ATOMS {
        return Err(JsValue::from_str("Q-Chem input atom count exceeds limit"));
    }
    let output = chematic_mol::write_qchem_input(&input).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Q-Chem input exceeds output limit"));
    }
    Ok(output)
}

/// Write Open Babel ADF Cartesian input from a JSON molecule record.
#[wasm_bindgen]
pub fn openbabel_adf_from_json(json: &str) -> Result<String, JsValue> {
    if json.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("ADF input JSON exceeds input limit"));
    }
    let input: chematic_mol::QchemInput =
        serde_json::from_str(json).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if input.atoms.len() > crate::WASM_MAX_ATOMS || !input.rem.is_empty() {
        return Err(JsValue::from_str(
            "ADF input atom count exceeds limit or REM is present",
        ));
    }
    let output = chematic_mol::write_openbabel_adf(
        &input
            .atoms
            .iter()
            .map(|a| (a.atomic_number, a.position))
            .collect::<Vec<_>>(),
        input.charge,
        input.multiplicity,
    )
    .map_err(|e| JsValue::from_str(&e))?;
    if output.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("ADF input exceeds output limit"));
    }
    Ok(output)
}
