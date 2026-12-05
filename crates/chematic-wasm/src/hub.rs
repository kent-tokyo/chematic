use super::*;

fn hub_options(all_frames: bool, perceive_bonds: bool) -> chematic_mol::HubOptions {
    chematic_mol::HubOptions {
        frames: if all_frames {
            chematic_mol::HubFrames::All
        } else {
            chematic_mol::HubFrames::Last
        },
        perceive_bonds,
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        ..chematic_mol::HubOptions::default()
    }
}

fn resolve(input_format: &str, file_name: Option<String>, text: &str) -> Result<String, JsValue> {
    if input_format.eq_ignore_ascii_case("auto") {
        chematic_mol::hub_detect_format(file_name.as_deref(), text)
            .map(str::to_string)
            .ok_or_else(|| JsValue::from_str("could not detect the input format"))
    } else {
        Ok(input_format.to_string())
    }
}

/// Convert text between any two registered formats (Open Babel IDs; see
/// `conversion_formats_json`). `input_format` may be `auto`.
#[wasm_bindgen]
pub fn convert_formats(
    text: &str,
    input_format: &str,
    output_format: &str,
    file_name: Option<String>,
    all_frames: bool,
    perceive_bonds: bool,
) -> Result<String, JsValue> {
    let input = resolve(input_format, file_name, text)?;
    let out = chematic_mol::hub_convert(
        text,
        &input,
        output_format,
        &hub_options(all_frames, perceive_bonds),
    )
    .map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(out)
}

/// Convert a single-model PDB using only explicitly listed CONECT bonds.
/// Unlisted pairs stay unbonded; alternate locations and models are refused.
#[wasm_bindgen]
pub fn convert_pdb_with_explicit_connectivity(
    text: &str,
    output_format: &str,
) -> Result<String, JsValue> {
    let mut options = hub_options(false, false);
    options.pdb_explicit_connectivity = true;
    let out = chematic_mol::hub_convert(text, "pdb", output_format, &options)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(out)
}

/// Every structure of a file as JSON (title, atomic_numbers, positions,
/// cell, charges, energy, properties, residues, and `smiles` of the graph,
/// with bonds perceived for coordinate-only formats).
#[wasm_bindgen]
pub fn read_structures_json(
    text: &str,
    input_format: &str,
    file_name: Option<String>,
    all_frames: bool,
) -> Result<String, JsValue> {
    let input = resolve(input_format, file_name, text)?;
    let options = hub_options(all_frames, true);
    let structures = chematic_mol::hub_read(&input, text, &options)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let mut rows = Vec::with_capacity(structures.len());
    for s in &structures {
        if s.atom_count() > WASM_MAX_ATOMS {
            return Err(JsValue::from_str("structure exceeds the WASM atom limit"));
        }
        let mut value = s.to_json();
        let smiles = chematic_mol::hub_write("smi", std::slice::from_ref(s), &options)
            .ok()
            .and_then(|t| {
                t.lines()
                    .next()
                    .map(|l| l.split('\t').next().unwrap_or("").to_string())
            });
        value["smiles"] = serde_json::json!(smiles);
        rows.push(value);
    }
    Ok(serde_json::Value::Array(rows).to_string())
}

/// Registered conversion formats as JSON: [{id, aliases, description, read, write}].
#[wasm_bindgen]
pub fn conversion_formats_json() -> String {
    chematic_mol::hub_formats_json().to_string()
}

/// Format ID detected from a file name and/or content, or undefined.
#[wasm_bindgen]
pub fn detect_conversion_format(file_name: Option<String>, text: &str) -> Option<String> {
    chematic_mol::hub_detect_format(file_name.as_deref(), text).map(str::to_string)
}
