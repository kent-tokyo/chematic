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

/// Convert text between registered formats with the default bond tolerance.
#[wasm_bindgen]
pub fn convert_formats(
    text: &str,
    input_format: &str,
    output_format: &str,
    file_name: Option<String>,
    all_frames: bool,
    perceive_bonds: bool,
) -> Result<String, JsValue> {
    convert_with_options(
        text,
        input_format,
        output_format,
        file_name,
        hub_options(all_frames, perceive_bonds),
    )
}

/// Generate screened 3D MOL2 from one SMILES and check chematic's read-back.
/// Other MOL2 readers may interpret the output differently.
#[wasm_bindgen]
pub fn smiles_to_mol2_3d_checked(
    smiles: &str,
    random_seed: i32,
    max_seeds: usize,
) -> Result<String, JsValue> {
    enforce_wasm_input_len("smiles", smiles)?;
    let out = chematic_mol::hub_smiles_to_mol2_3d_checked(smiles, random_seed, max_seeds)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(out)
}

/// Return MOL2 text and selected source-graph losses and stereo risks as JSON.
/// This is not an exhaustive loss report. Indices refer to source graphs.
#[wasm_bindgen]
pub fn convert_to_mol2_with_report_json(
    text: &str,
    input_format: &str,
    file_name: Option<String>,
    all_frames: bool,
    perceive_bonds: bool,
) -> Result<String, JsValue> {
    let input = resolve(input_format, file_name, text)?;
    let report = chematic_mol::hub_convert_to_mol2_with_report(
        text,
        &input,
        &hub_options(all_frames, perceive_bonds),
    )
    .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let json = serde_json::to_string(&report).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(json)
}

/// Convert to MOL2, reading every record back before returning it. Returns
/// JSON with `text` (null unless every record is MOL2), per-record `records`
/// (`format`, `method`, `text`, `expected_identity`, `plain_mol2_identity`,
/// `plain_mol2_preserved`, `reason`) and counts. A record that cannot be
/// written as checked MOL2 becomes V2000 MOL when `allow_mol_fallback`.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)]
pub fn convert_to_mol2_checked_json(
    text: &str,
    input_format: &str,
    file_name: Option<String>,
    all_frames: bool,
    perceive_bonds: bool,
    random_seed: i32,
    max_seeds: usize,
    allow_mol_fallback: bool,
) -> Result<String, JsValue> {
    let input = resolve(input_format, file_name, text)?;
    let check = chematic_mol::HubMol2CheckOptions {
        random_seed,
        max_seeds,
        allow_mol_fallback,
    };
    let result = chematic_mol::hub_convert_to_mol2_checked(
        text,
        &input,
        &hub_options(all_frames, perceive_bonds),
        &check,
    )
    .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let json = serde_json::to_string(&result).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(json)
}

/// Return JSON with `text`, `format`, and `mol2_rejection` (null on success).
/// Other readers may interpret the output differently.
#[wasm_bindgen]
pub fn smiles_to_mol2_or_mol_checked(
    smiles: &str,
    random_seed: i32,
    max_seeds: usize,
) -> Result<String, JsValue> {
    enforce_wasm_input_len("smiles", smiles)?;
    let result = chematic_mol::hub_smiles_to_mol2_or_mol_checked(smiles, random_seed, max_seeds)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let out = serde_json::json!({"text": result.text, "format": result.format,
                                 "mol2_rejection": result.mol2_rejection})
    .to_string();
    if out.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(out)
}

/// Convert formats with a caller-specified finite bond tolerance in Å.
#[wasm_bindgen]
pub fn convert_formats_with_tolerance(
    text: &str,
    input_format: &str,
    output_format: &str,
    file_name: Option<String>,
    all_frames: bool,
    perceive_bonds: bool,
    bond_tolerance: f64,
) -> Result<String, JsValue> {
    let options = with_tolerance(hub_options(all_frames, perceive_bonds), bond_tolerance)?;
    convert_with_options(text, input_format, output_format, file_name, options)
}

fn with_tolerance(
    mut options: chematic_mol::HubOptions,
    tolerance: f64,
) -> Result<chematic_mol::HubOptions, JsValue> {
    if !tolerance.is_finite() {
        return Err(JsValue::from_str("bond_tolerance must be finite"));
    }
    options.bond_tolerance = tolerance;
    Ok(options)
}

fn convert_with_options(
    text: &str,
    input_format: &str,
    output_format: &str,
    file_name: Option<String>,
    options: chematic_mol::HubOptions,
) -> Result<String, JsValue> {
    let input = resolve(input_format, file_name, text)?;
    let out = chematic_mol::hub_convert(text, &input, output_format, &options)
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
    read_with_options(text, input_format, file_name, hub_options(all_frames, true))
}

/// Every structure as JSON, using a finite bond tolerance in Å.
#[wasm_bindgen]
pub fn read_structures_json_with_tolerance(
    text: &str,
    input_format: &str,
    file_name: Option<String>,
    all_frames: bool,
    bond_tolerance: f64,
) -> Result<String, JsValue> {
    let options = with_tolerance(hub_options(all_frames, true), bond_tolerance)?;
    read_with_options(text, input_format, file_name, options)
}

fn read_with_options(
    text: &str,
    input_format: &str,
    file_name: Option<String>,
    options: chematic_mol::HubOptions,
) -> Result<String, JsValue> {
    let input = resolve(input_format, file_name, text)?;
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

/// Compare two molecules aspect by aspect: JSON with `same`, `worst`,
/// `source_smiles`, `target_smiles` and `aspects` (`aspect`, `status`,
/// `detail`, `source_atoms`), as Python `diff_molecules`.
#[wasm_bindgen]
pub fn diff_molecules_json(source: &crate::MolHandle, target: &crate::MolHandle) -> String {
    let diff = chematic_mol::chem_diff::diff_molecules(&source.inner, &target.inner);
    let mut value = serde_json::to_value(&diff).unwrap_or_default();
    value["worst"] = diff.worst().as_str().into();
    value.to_string()
}

/// Convert and check every record (write alone, read back, compare). JSON
/// with `accepted`, `rejected`, `output` (accepted records concatenated)
/// and `records` (`index`, `title`, `accepted`, `output`, `diff`, `fields`,
/// `error`). `policy`: `strict`, `allow_loss` or `report_only`, with optional
/// `+title`, `+properties`, `+coordinates`, `+cell`, `+formal_charges`,
/// `+partial_charges`, `+charge`, `+multiplicity`, `+energy`, `+residues`
/// and/or `+dimensionality` requirements. CDX output is unavailable (binary).
#[wasm_bindgen]
pub fn convert_checked_json(
    text: &str,
    input_format: &str,
    output_format: &str,
    policy: &str,
    file_name: Option<String>,
    all_frames: bool,
    perceive_bonds: bool,
) -> Result<String, JsValue> {
    let policy = chematic_mol::HubCheckSpec::parse(policy)
        .ok_or_else(|| JsValue::from_str("policy must be strict, allow_loss or report_only, optionally followed by +title, +properties, +coordinates, +cell, +formal_charges, +partial_charges, +charge, +multiplicity, +energy, +residues and/or +dimensionality"))?;
    if chematic_mol::hub_format(output_format).is_some_and(|f| f.id == "cdx") {
        return Err(JsValue::from_str("CDX output is binary; use CDXML"));
    }
    let input = resolve(input_format, file_name, text)?;
    let result = chematic_mol::hub_convert_checked_with_spec(
        text.as_bytes(),
        &input,
        output_format,
        &hub_options(all_frames, perceive_bonds),
        policy,
    )
    .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let mut value = serde_json::to_value(&result).map_err(|e| JsValue::from_str(&e.to_string()))?;
    value["policy"] =
        serde_json::to_value(policy).map_err(|e| JsValue::from_str(&e.to_string()))?;
    for (record, json) in result
        .records
        .iter()
        .zip(value["records"].as_array_mut().into_iter().flatten())
    {
        json["output"] = record
            .output
            .as_ref()
            .map(|b| String::from_utf8_lossy(b).into_owned())
            .into();
    }
    value["output"] = String::from_utf8_lossy(&result.accepted_output())
        .into_owned()
        .into();
    let json = value.to_string();
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str("output exceeds the WASM output limit"));
    }
    Ok(json)
}

#[cfg(test)]
mod checked_tests {
    use super::*;

    fn handle(smiles: &str) -> crate::MolHandle {
        crate::MolHandle {
            inner: std::rc::Rc::new(chematic_smiles::parse(smiles).unwrap()),
        }
    }

    #[test]
    fn diff_and_checked_conversion_json() {
        let v: serde_json::Value = serde_json::from_str(&diff_molecules_json(
            &handle("C[C@H](N)O"),
            &handle("CC(N)O"),
        ))
        .unwrap();
        assert_eq!(v["same"], false);
        assert_eq!(v["worst"], "lost");
        let json = convert_checked_json(
            "CCO e\nC[C@H](N)O a\n",
            "smi",
            "sdf",
            "strict",
            None,
            false,
            true,
        )
        .unwrap();
        let v: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(v["accepted"], 2);
        assert_eq!(v["output"].as_str().unwrap().matches("$$$$").count(), 2);
        let mol2 =
            convert_checked_json("C[C@H](N)O a\n", "smi", "mol2", "strict", None, false, true)
                .unwrap();
        let v: serde_json::Value = serde_json::from_str(&mol2).unwrap();
        assert_eq!(v["rejected"], 1);
    }
    #[test]
    fn required_cell_rejects_vasp_to_xyz_loss() {
        let vasp = "carbon\n1.0\n10 0 0\n0 10 0\n0 0 10\nC\n1\nDirect\n0 0 0\n";
        for (policy, accepted) in [("report_only", 1), ("report_only+cell", 0)] {
            let json =
                convert_checked_json(vasp, "vasp", "xyz", policy, None, false, true).unwrap();
            let result: serde_json::Value = serde_json::from_str(&json).unwrap();
            assert_eq!(result["accepted"], accepted);
        }
    }
    #[test]
    fn required_sdf_properties_reject_data_loss() {
        let sdf = "methane\n  chematic          2D\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n> <ID>\n123\n\n$$$$\n";
        for (policy, expected) in [("strict", 1), ("strict+properties", 0)] {
            let json = convert_checked_json(sdf, "sdf", "smi", policy, None, false, true).unwrap();
            let result: serde_json::Value = serde_json::from_str(&json).unwrap();
            assert_eq!(result["accepted"], expected);
        }
    }
}
