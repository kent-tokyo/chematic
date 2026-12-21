use super::*;

/// Exact bounded XML 1.0 CML source retention. Requires one CML-namespace
/// molecule root; rejects nested molecules/DTDs. Chemistry, references and
/// stereo remain opaque, with no interpretation or schema validation promised.
#[wasm_bindgen]
pub fn roundtrip_cml_source(text: &str) -> Result<String, JsValue> {
    chematic_mol::roundtrip_cml_source_with_limits(
        text,
        &chematic_mol::ConversionLimits {
            mol2: chematic_mol::Mol2ParseLimits {
                max_input_bytes: WASM_MAX_INPUT_BYTES,
                max_atoms: WASM_MAX_ATOMS,
                ..Default::default()
            },
            max_output_bytes: WASM_MAX_OUTPUT_BYTES,
        },
    )
    .map_err(|error| JsValue::from_str(&error.to_string()))
}

/// Checked CML graph/Cartesian/name profile; refuses unrepresented payload.
#[wasm_bindgen]
pub fn project_cml_to_cjson(text: &str) -> Result<String, JsValue> {
    chematic_mol::project_cml_to_cjson_with_limits(
        text,
        &chematic_mol::ConversionLimits {
            mol2: chematic_mol::Mol2ParseLimits {
                max_input_bytes: WASM_MAX_INPUT_BYTES,
                max_atoms: WASM_MAX_ATOMS,
                ..Default::default()
            },
            max_output_bytes: WASM_MAX_OUTPUT_BYTES,
        },
    )
    .map_err(|error| JsValue::from_str(&error.to_string()))
}

/// Checked local CJSON graph/Cartesian/name projection; throws on opaque
/// fields, partial charges or conflicting names. No source chemistry validation.
#[wasm_bindgen]
pub fn project_cjson_to_cml(text: &str) -> Result<String, JsValue> {
    chematic_mol::project_cjson_to_cml_with_limits(
        text,
        &chematic_mol::ConversionLimits {
            mol2: chematic_mol::Mol2ParseLimits {
                max_input_bytes: WASM_MAX_INPUT_BYTES,
                max_atoms: WASM_MAX_ATOMS,
                ..Default::default()
            },
            max_output_bytes: WASM_MAX_OUTPUT_BYTES,
        },
    )
    .map_err(|error| JsValue::from_str(&error.to_string()))
}

/// Replace only ar bond tokens in a bounded neutral aromatic MOL2 record.
/// Retains atom types and every other source byte; errors throw, no partial text.
#[wasm_bindgen]
pub fn kekulize_mol2_record(text: &str) -> Result<String, JsValue> {
    chematic_mol::kekulize_mol2_record(text).map_err(|error| JsValue::from_str(&error.to_string()))
}

/// Parse a Tripos MOL2 string and return SMILES.
///
/// Returns `"error:<msg>"` on failure.
#[wasm_bindgen]
pub fn mol2_to_smiles(mol2_str: &str) -> String {
    match chematic_mol::parse_mol2(mol2_str) {
        Ok((mol, _)) => chematic_smiles::write(&mol),
        Err(e) => format!("error:{e}"),
    }
}

/// Convert a SMILES to a minimal Tripos MOL2 string (no 3D coordinates).
///
/// Optional `atom_bond_adjacent=true` emits ATOM → BOND → UNITY. Some
/// readers (including Open Babel 3.2.1) ignore UNITY charges in this order.
/// Omit it to retain existing bytes. Returns `"error:<msg>"` on parse failure.
#[wasm_bindgen]
pub fn smiles_to_mol2(smiles: &str, atom_bond_adjacent: Option<bool>) -> String {
    let order = if atom_bond_adjacent.unwrap_or(false) {
        chematic_mol::Mol2SectionOrder::AtomBondAdjacent
    } else {
        chematic_mol::Mol2SectionOrder::default()
    };
    match chematic_smiles::parse(smiles) {
        Ok(mol) => chematic_mol::write_mol2_with_section_order(&mol, &[], order),
        Err(e) => format!("error:{e}"),
    }
}

fn bounded_mol2_record(text: &str) -> Result<chematic_mol::Mol2SourceRecord, String> {
    chematic_mol::parse_mol2_source_record_with_limits(
        text,
        &chematic_mol::Mol2ParseLimits {
            max_input_bytes: WASM_MAX_INPUT_BYTES,
            max_atoms: WASM_MAX_ATOMS,
            ..Default::default()
        },
    )
    .map_err(|error| error.to_string())
}

fn bounded_cjson_record(text: &str) -> Result<chematic_mol::CjsonRecord, String> {
    chematic_mol::parse_cjson_record_with_limits(
        text,
        &chematic_mol::CjsonParseLimits {
            max_input_bytes: WASM_MAX_INPUT_BYTES,
            max_atoms: WASM_MAX_ATOMS,
            ..Default::default()
        },
    )
    .map_err(|error| error.to_string())
}

/// Inspect strictly validated CJSON with exact source and opaque field paths.
#[wasm_bindgen]
pub fn parse_cjson_record_json(text: &str) -> Result<String, JsValue> {
    let record = bounded_cjson_record(text).map_err(|error| JsValue::from_str(&error))?;
    let json = record.to_json().to_string();
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str(
            "CJSON record JSON exceeds maximum output size",
        ));
    }
    Ok(json)
}

/// Validate the local CJSON profile and retain the exact UTF-8 source.
#[wasm_bindgen]
pub fn roundtrip_cjson_record(text: &str) -> Result<String, JsValue> {
    bounded_cjson_record(text)
        .map(|record| chematic_mol::write_cjson_record(&record))
        .map_err(|error| JsValue::from_str(&error))
}

/// Checked MOL2/CJSON/CML conversion using the shared report schema.
#[wasm_bindgen]
pub fn convert_with_report_json(
    text: &str,
    input_format: &str,
    output_format: &str,
    policy: &str,
) -> Result<String, JsValue> {
    let limits = chematic_mol::ConversionLimits {
        mol2: chematic_mol::Mol2ParseLimits {
            max_input_bytes: WASM_MAX_INPUT_BYTES,
            max_atoms: WASM_MAX_ATOMS,
            ..Default::default()
        },
        max_output_bytes: WASM_MAX_OUTPUT_BYTES,
    };
    chematic_mol::convert_with_report_json(text, input_format, output_format, policy, &limits)
        .map_err(|error| JsValue::from_str(&error.to_string()))
}

/// Inspect partial charges, atom types and source retention for MOL2.
#[wasm_bindgen]
pub fn parse_mol2_record_json(text: &str) -> Result<String, JsValue> {
    let record = bounded_mol2_record(text).map_err(|error| JsValue::from_str(&error))?;
    let json = record.to_json().to_string();
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str(
            "MOL2 record JSON exceeds maximum output size",
        ));
    }
    Ok(json)
}

/// Validate one MOL2 record and preserve its exact source, including metadata.
#[wasm_bindgen]
pub fn roundtrip_mol2_record(text: &str) -> Result<String, JsValue> {
    bounded_mol2_record(text)
        .map(|record| chematic_mol::write_mol2_source_record(&record))
        .map_err(|error| JsValue::from_str(&error))
}

pub(crate) fn common_format_name(format: &str) -> Option<String> {
    match format
        .to_ascii_lowercase()
        .trim_start_matches('.')
        .replace('-', "_")
        .as_str()
    {
        "smi" | "smiles" => Some("smiles".to_string()),
        "mol" => Some("mol".to_string()),
        "sdf" => Some("sdf".to_string()),
        "v3000" | "mol_v3000" => Some("mol_v3000".to_string()),
        "gjf" | "com" => Some("gjf".to_string()),
        "mol2" => Some("mol2".to_string()),
        "cml" => Some("cml".to_string()),
        "cjson" => Some("cjson".to_string()),
        "moljson" => Some("moljson".to_string()),
        "cdxml" => Some("cdxml".to_string()),
        _ => None,
    }
}

fn parse_common_format(text: &str, format: &str) -> Result<chematic_core::Molecule, String> {
    match format {
        "smiles" => chematic_smiles::parse(text).map_err(|e| e.to_string()),
        "mol" => chematic_mol::parse_mol(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string()),
        "mol_v3000" => chematic_mol::parse_mol_v3000(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string()),
        "mol2" => chematic_mol::parse_mol2(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string()),
        "cml" => chematic_mol::parse_cml(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string()),
        "cjson" => chematic_mol::parse_cjson_checked_with_limits(
            text,
            &chematic_mol::CjsonParseLimits {
                max_input_bytes: WASM_MAX_INPUT_BYTES,
                max_atoms: WASM_MAX_ATOMS,
                ..Default::default()
            },
        )
        .map(|(mol, _)| mol)
        .map_err(|e| e.to_string()),
        "moljson" => chematic_mol::parse_moljson(text).map_err(|e| e.to_string()),
        "cdxml" => chematic_mol::parse_cdxml(text)
            .map(|(mol, _)| mol)
            .map_err(|e| e.to_string()),
        _ => Err(format!("unsupported input format: {format}")),
    }
}

type CommonGeometry = (chematic_core::Molecule, Vec<(f64, f64, f64)>);

fn parse_common_geometry(text: &str, input: &str, output: &str) -> Result<CommonGeometry, String> {
    if output == "cjson" && matches!(input, "mol" | "mol_v3000") {
        let parsed = if input == "mol" {
            chematic_mol::parse_mol_with_coords_3d(text)
        } else {
            chematic_mol::parse_mol_v3000_with_coords_3d(text)
        };
        return parsed
            .map(|(mol, _, coords)| (mol, coords))
            .map_err(|e| e.to_string());
    }
    parse_common_format(text, input).map(|mol| (mol, Vec::new()))
}

fn write_common_format(
    mol: &chematic_core::Molecule,
    coords: &[(f64, f64, f64)],
    output: &str,
) -> Result<String, JsValue> {
    let result = match output {
        "smiles" => chematic_smiles::canonical_smiles(mol),
        "mol" => chematic_mol::write_mol(mol, &chematic_mol::MolMetadata::default()),
        "sdf" => format!(
            "{}$$$$\n",
            chematic_mol::write_mol(mol, &chematic_mol::MolMetadata::default())
        ),
        "mol_v3000" => {
            chematic_mol::write_mol_v3000(mol, &chematic_mol::MolMetadata::default(), &[])
        }
        "mol2" => chematic_mol::write_mol2(mol, &[]),
        "cml" => chematic_mol::write_cml(mol, None),
        "cjson" => chematic_mol::write_cjson_checked(mol, coords)
            .map_err(|error| JsValue::from_str(&error.to_string()))?,
        "moljson" => chematic_mol::write_moljson(mol),
        "cdxml" => chematic_mol::write_cdxml(mol, &[]),
        _ => {
            return Err(JsValue::from_str(&format!(
                "unsupported output format: {output}"
            )));
        }
    };
    Ok(result)
}

fn project_source_format(text: &str, input: &str, output: &str) -> Result<Option<String>, JsValue> {
    if input == "cml" && output == "cml" {
        return roundtrip_cml_source(text).map(Some);
    }
    if input == "cjson" && output == "cml" {
        return project_cjson_to_cml(text).map(Some);
    }
    if input == "cml" && output == "cjson" {
        return project_cml_to_cjson(text).map(Some);
    }
    if input == "mol2" && output == "cjson" {
        let projected = chematic_mol::project_mol2_to_cjson_with_limits(
            text,
            &chematic_mol::ConversionLimits {
                mol2: chematic_mol::Mol2ParseLimits {
                    max_input_bytes: WASM_MAX_INPUT_BYTES,
                    max_atoms: WASM_MAX_ATOMS,
                    ..Default::default()
                },
                max_output_bytes: WASM_MAX_OUTPUT_BYTES,
            },
        )
        .map_err(|error| JsValue::from_str(&error.to_string()))?;
        return Ok(Some(projected));
    }
    if input == "cjson" && output == "cjson" {
        return roundtrip_cjson_record(text).map(Some);
    }
    Ok(None)
}

/// Convert between common topology-bearing molecular formats.
///
/// This is the WASM counterpart of Python's `convert_format`. It supports
/// SMILES, MOL/SDF, MOL V3000, MOL2, CML, ChemicalJSON, MolJSON, and CDXML.
/// MOL2-to-MOL2, CJSON-to-CJSON, and V3000-to-V3000 validate and retain exact source.
/// GJF/COM supports only
/// same-format retention of a bounded single Cartesian job, including opaque
/// job sections (not a Gaussian job validator).
/// V2000/V3000-to-CJSON also
/// CJSON-to-CML retains the local indexed graph, source XYZ and name after reparse;
/// opaque fields/stereo/unit cells, partial charges and conflicting names throw.
/// Source chemistry and coordinate-derived stereo are not validated.
/// V2000/V3000-to-CJSON also
/// carries source-order x/y/z values; it does not retain opaque metadata or
/// verify cross-format stereo.
/// MOL2-to-CJSON checks
/// graph/xyz/name/complete declared partial charges on reparse and refuses
/// incomplete or undeclared charge columns. Other MOL2 metadata and stereo
/// are not retained or verified; use convert_with_report_json for losses.
/// NO_CHARGES zero placeholders are omitted as explicitly unassigned values.
/// Other conversions use
/// the topology-only bridge and do not carry format-specific metadata.
/// CML-to-CML retains one bounded XML 1.0 CML-namespace molecule document exactly;
/// chemistry/references/stereo remain opaque, with no edits or validation promised.
/// SDF-to-SDF retains every validated source record. Other MOL/SDF input routes
/// require exactly one CTAB and omit SD fields; SDF output is one framed record.
/// CML-to-CJSON verifies a bounded graph/Cartesian/name profile on reparse,
/// including inferred H counts, and refuses unrepresented payload (2D, stereo,
/// aromatic/query/zero bonds, unknown attributes/elements).
/// Molecule/atom/bond IDs are document-local references; their spelling and
/// lexical XML are omitted.
/// Graph-projected CJSON output refuses in-memory properties outside the local
/// profile. MOL2 projection and exact CJSON retention keep separate contracts.
#[wasm_bindgen]
pub fn convert_common_format(
    text: &str,
    input_format: &str,
    output_format: &str,
) -> Result<String, JsValue> {
    if text.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str(&format!(
            "format input exceeds maximum input size ({} > {WASM_MAX_INPUT_BYTES} bytes)",
            text.len()
        )));
    }
    let input = common_format_name(input_format).ok_or_else(|| {
        JsValue::from_str(&format!("unsupported molecular format: {input_format}"))
    })?;
    let output = common_format_name(output_format).ok_or_else(|| {
        JsValue::from_str(&format!("unsupported molecular format: {output_format}"))
    })?;
    if input == "gjf" || output == "gjf" {
        if input != output {
            return Err(JsValue::from_str(
                "GJF/COM conversion supports same-format source retention only",
            ));
        }
        return roundtrip_gjf_record(text);
    }
    if input == "sdf" && output == "sdf" {
        return roundtrip_sdf_source(text);
    }
    let text = if matches!(input.as_str(), "mol" | "sdf") {
        super::sdf_source::single_block(text)?
    } else {
        text
    };
    let input = if matches!(input.as_str(), "mol" | "sdf") {
        if text
            .lines()
            .nth(3)
            .is_some_and(|line| line.trim_end().ends_with("V3000"))
        {
            "mol_v3000".to_owned()
        } else {
            "mol".to_owned()
        }
    } else {
        input
    };
    if input == "mol2" && output == "mol2" {
        return roundtrip_mol2_record(text);
    }
    if input == "mol_v3000" && output == "mol_v3000" {
        return super::roundtrip_mol_v3000_block(text);
    }
    if let Some(projected) = project_source_format(text, &input, &output)? {
        return Ok(projected);
    }
    let (mol, coords) =
        parse_common_geometry(text, &input, &output).map_err(|e| JsValue::from_str(&e))?;
    if mol.atom_count() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str(&format!(
            "format input exceeds maximum atom count ({WASM_MAX_ATOMS})"
        )));
    }
    write_common_format(&mol, &coords, &output)
}

/// Write a molecule to AutoDock PDBQT format.
///
/// `coords_json` — JSON array of `[x,y,z]` arrays (Å). Pass `"[]"` for zero coords.
/// `charges_json` — JSON array of partial charges. Pass `"[]"` to write zeros.
/// `name` — ligand name for the REMARK header.
///
/// Returns the PDBQT string, or `"error:<msg>"` on failure.
#[wasm_bindgen]
pub fn smiles_to_pdbqt(smiles: &str, coords_json: &str, charges_json: &str, name: &str) -> String {
    if smiles.len() > WASM_MAX_INPUT_BYTES
        || coords_json.len() > WASM_MAX_JSON_STRING_BYTES
        || charges_json.len() > WASM_MAX_JSON_STRING_BYTES
        || name.len() > WASM_MAX_JSON_STRING_BYTES
    {
        return "error:input exceeds WASM size limits".to_string();
    }
    let mol = match chematic_smiles::parse(smiles) {
        Ok(m) => m,
        Err(e) => return format!("error:{e}"),
    };
    if mol.atom_count() > WASM_MAX_ATOMS {
        return format!("error:molecule too large (max {WASM_MAX_ATOMS} atoms)");
    }
    let coords: Vec<(f64, f64, f64)> = match serde_json::from_str::<Vec<[f64; 3]>>(coords_json) {
        Ok(values) => values.into_iter().map(|c| (c[0], c[1], c[2])).collect(),
        Err(e) => return format!("error:coords JSON parse error: {e}"),
    };
    let charges: Vec<f64> = match serde_json::from_str(charges_json) {
        Ok(values) => values,
        Err(e) => return format!("error:charges JSON parse error: {e}"),
    };
    chematic_mol::write_pdbqt(&mol, &coords, &charges, name)
}

/// Non-standard InChI-like string from SMILES (pure-Rust, starts with
/// `InChI=1/`). It is not IUPAC standard InChI and does not match standard
/// InChI strings or keys. Use `standard_inchi_from_smiles` from a build with
/// the `standard-inchi` feature for standard InChI.
///
/// Returns `"error:<msg>"` on parse failure.
#[wasm_bindgen]
pub fn approximate_inchi_from_smiles(smiles: &str) -> String {
    if smiles.len() > WASM_MAX_INPUT_BYTES {
        return format!(
            "error:SMILES exceeds maximum input size ({} > {WASM_MAX_INPUT_BYTES} bytes)",
            smiles.len()
        );
    }
    match chematic_smiles::parse(smiles) {
        Ok(mol) if mol.atom_count() <= WASM_MAX_ATOMS => chematic_inchi::approximate_inchi(&mol),
        Ok(_) => format!("error:SMILES exceeds maximum atom count ({WASM_MAX_ATOMS})"),
        Err(e) => format!("error:{e}"),
    }
}

/// @deprecated Not standard InChI. Use `standard_inchi_from_smiles` for database
/// lookup, or `approximate_inchi_from_smiles` for the same value under its new name.
#[wasm_bindgen]
pub fn inchi_from_smiles(smiles: &str) -> String {
    approximate_inchi_from_smiles(smiles)
}

/// Non-standard InChIKey-shaped identifier from SMILES (27 characters, second
/// block ends in `NA`). It is not a standard IUPAC InChIKey and must not be
/// compared with one. Use `standard_inchikey_from_smiles` from a build with
/// the `standard-inchi` feature for database lookup.
///
/// Returns `"error:<msg>"` on parse failure.
#[wasm_bindgen]
pub fn approximate_inchikey_from_smiles(smiles: &str) -> String {
    if smiles.len() > WASM_MAX_INPUT_BYTES {
        return format!(
            "error:SMILES exceeds maximum input size ({} > {WASM_MAX_INPUT_BYTES} bytes)",
            smiles.len()
        );
    }
    match chematic_smiles::parse(smiles) {
        Ok(mol) if mol.atom_count() <= WASM_MAX_ATOMS => {
            let inchi_str = chematic_inchi::approximate_inchi(&mol);
            chematic_inchi::approximate_inchi_key(&inchi_str)
        }
        Ok(_) => format!("error:SMILES exceeds maximum atom count ({WASM_MAX_ATOMS})"),
        Err(e) => format!("error:{e}"),
    }
}

/// @deprecated Not standard InChI. Use `standard_inchikey_from_smiles` for database
/// lookup, or `approximate_inchikey_from_smiles` for the same value under its new name.
#[wasm_bindgen]
pub fn inchikey_from_smiles(smiles: &str) -> String {
    approximate_inchikey_from_smiles(smiles)
}

#[cfg(feature = "standard-inchi")]
fn standard_input(smiles: &str) -> Result<chematic_core::Molecule, JsValue> {
    if smiles.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str(&format!(
            "SMILES exceeds maximum input size ({} > {WASM_MAX_INPUT_BYTES} bytes)",
            smiles.len()
        )));
    }
    let mol = chematic_smiles::parse(smiles).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if mol.atom_count() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str(&format!(
            "SMILES exceeds maximum atom count ({WASM_MAX_ATOMS})"
        )));
    }
    Ok(mol)
}

/// One row of `enumerate_stereo_isomers_json`. `inchi` and `inchikey` are the
/// non-standard pure-Rust identifiers; `standard_inchi` and `standard_inchikey`
/// are added with the `standard-inchi` feature and are `null` when the IUPAC
/// library refuses the molecule.
pub(crate) fn stereo_isomer_json(smiles: &str, mol: &chematic_core::Molecule) -> String {
    let inchi = chematic_inchi::approximate_inchi(mol);
    let inchikey = chematic_inchi::approximate_inchi_key(&inchi);
    #[cfg(feature = "standard-inchi")]
    let standard = {
        let quoted = |value: Option<String>| match value {
            Some(value) => format!("\"{}\"", escape_json_string(&value)),
            None => "null".to_owned(),
        };
        let standard = chematic_inchi::standard_inchi(mol).ok();
        let key = standard
            .as_deref()
            .and_then(|inchi| chematic_inchi::standard_inchi_key(inchi).ok());
        format!(
            r#","standard_inchi":{},"standard_inchikey":{}"#,
            quoted(standard),
            quoted(key)
        )
    };
    #[cfg(not(feature = "standard-inchi"))]
    let standard = "";
    format!(
        r#"{{"smiles":"{}","inchi":"{}","inchikey":"{}"{standard}}}"#,
        escape_json_string(smiles),
        escape_json_string(&inchi),
        escape_json_string(&inchikey),
    )
}

#[cfg(feature = "standard-inchi")]
pub(crate) fn standard_inchi_of(mol: &chematic_core::Molecule) -> Result<String, JsValue> {
    chematic_inchi::standard_inchi(mol).map_err(|e| JsValue::from_str(&e.to_string()))
}

#[cfg(feature = "standard-inchi")]
pub(crate) fn standard_inchikey_of(mol: &chematic_core::Molecule) -> Result<String, JsValue> {
    let inchi = standard_inchi_of(mol)?;
    chematic_inchi::standard_inchi_key(&inchi).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Standard IUPAC InChI (`InChI=1S/...`) from SMILES, computed by the bundled
/// IUPAC InChI library 1.07.5 (the same output as the native builds, unlike
/// the non-standard [`inchi_from_smiles`]). Throws on a parse error or when
/// the library refuses the molecule. Needs the `standard-inchi` feature (on
/// in the published npm package).
#[cfg(feature = "standard-inchi")]
#[wasm_bindgen]
pub fn standard_inchi_from_smiles(smiles: &str) -> Result<String, JsValue> {
    standard_inchi_of(&standard_input(smiles)?)
}

/// Report the feature needed to generate standard InChI in custom builds.
#[cfg(not(feature = "standard-inchi"))]
#[wasm_bindgen]
pub fn standard_inchi_from_smiles(_smiles: &str) -> Result<String, JsValue> {
    Err(JsValue::from_str(
        "standard_inchi_from_smiles requires the standard-inchi feature",
    ))
}

/// Standard IUPAC InChIKey (`XXXXXXXXXXXXXX-XXXXXXXXSA-N`) from SMILES; see
/// [`standard_inchi_from_smiles`].
#[cfg(feature = "standard-inchi")]
#[wasm_bindgen]
pub fn standard_inchikey_from_smiles(smiles: &str) -> Result<String, JsValue> {
    standard_inchikey_of(&standard_input(smiles)?)
}

/// Report the feature needed to generate standard InChIKey in custom builds.
#[cfg(not(feature = "standard-inchi"))]
#[wasm_bindgen]
pub fn standard_inchikey_from_smiles(_smiles: &str) -> Result<String, JsValue> {
    Err(JsValue::from_str(
        "standard_inchikey_from_smiles requires the standard-inchi feature",
    ))
}

/// Retain exact single Cartesian GJF source without regenerating job sections.
/// Opaque sections are not interpreted; no external files are opened.
#[wasm_bindgen]
pub fn roundtrip_gjf_record(text: &str) -> Result<String, JsValue> {
    let record = chematic_mol::parse_gjf_source_record_with_limits(
        text,
        &chematic_mol::GaussianParseLimits {
            max_input_bytes: WASM_MAX_INPUT_BYTES,
            max_atoms: WASM_MAX_ATOMS,
            ..Default::default()
        },
    )
    .map_err(|error| JsValue::from_str(&error.to_string()))?;
    Ok(chematic_mol::write_gjf_source_record(&record))
}
