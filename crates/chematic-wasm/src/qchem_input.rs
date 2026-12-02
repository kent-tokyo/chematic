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
    if input.atoms.len() > crate::WASM_MAX_ATOMS || !input.rem.is_empty() || input.comment.is_some()
    {
        return Err(JsValue::from_str(
            "ADF input atom count exceeds limit or Q-Chem fields are present",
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

/// Read a bounded Open Babel Cartesian ADF template as JSON.
#[wasm_bindgen]
pub fn parse_adf_input_json(text: &str) -> Result<String, JsValue> {
    if text.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("ADF input limit exceeded"));
    }
    let record = chematic_mol::parse_adf_input(text).map_err(|e| JsValue::from_str(&e))?;
    if record.atoms.len() > crate::WASM_MAX_ATOMS {
        return Err(JsValue::from_str("ADF atom limit exceeded"));
    }
    let output = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if output.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("ADF output limit exceeded"));
    }
    Ok(output)
}

/// Write a bounded Open Babel Cartesian ADF template from JSON.
#[wasm_bindgen]
pub fn write_adf_input_json(text: &str) -> Result<String, JsValue> {
    if text.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("ADF input limit exceeded"));
    }
    let record: chematic_mol::AdfInput =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if record.atoms.len() > crate::WASM_MAX_ATOMS {
        return Err(JsValue::from_str("ADF atom limit exceeded"));
    }
    let output = chematic_mol::write_adf_input(&record).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("ADF output limit exceeded"));
    }
    Ok(output)
}

/// Write a Molpro XYZ geometry from a JSON array of atoms; no electronic state is inferred.
#[wasm_bindgen]
pub fn molpro_geometry_from_json(text: &str) -> Result<String, JsValue> {
    if text.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("Molpro input limit exceeded"));
    }
    let atoms: Vec<chematic_mol::QchemAtom> =
        serde_json::from_str(text).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if atoms.len() > crate::WASM_MAX_ATOMS {
        return Err(JsValue::from_str("Molpro atom limit exceeded"));
    }
    let rows: Vec<_> = atoms
        .iter()
        .map(|a| (a.atomic_number, a.position))
        .collect();
    let output = chematic_mol::write_molpro_geometry(&rows).map_err(|e| JsValue::from_str(&e))?;
    if output.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Molpro output limit exceeded"));
    }
    Ok(output)
}

/// Read one Cartesian Q-Chem job as JSON.
#[wasm_bindgen]
pub fn parse_qchem_input_json(text: &str) -> Result<String, JsValue> {
    if text.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("Q-Chem input limit exceeded"));
    }
    let record = chematic_mol::parse_qchem_input(text).map_err(|e| JsValue::from_str(&e))?;
    if record.atoms.len() > crate::WASM_MAX_ATOMS {
        return Err(JsValue::from_str("Q-Chem atom limit exceeded"));
    }
    let output = serde_json::to_string(&record).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if output.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("Q-Chem output limit exceeded"));
    }
    Ok(output)
}
