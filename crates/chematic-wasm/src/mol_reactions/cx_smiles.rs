use super::*;

/// Parse CXSMILES and return preserved metadata as JSON.
///
/// Metadata includes atom labels, molfile atom values, properties, radicals,
/// coordinates and supported bond annotations. The `cxsmiles` field uses the
/// legacy writer and does not retain atom values or coordinates. Its wavy bond indices and
/// start atoms are not guaranteed to round-trip; use `wavyBonds` to inspect
/// input and `normalize_cxsmiles_wavy_checked` for supported wavy output.
/// Returns error if atom count exceeds 10,000.
#[wasm_bindgen]
pub fn parse_cxsmiles_json(s: &str) -> Result<String, JsValue> {
    enforce_wasm_input_len("cxsmiles", s)?;
    let (cx, origins) = chematic_smiles::cx::parse_cxsmiles_with_wavy_origins(s)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    enforce_wasm_molecule_size(&cx.mol)?;
    let coordinates = chematic_smiles::cx::cx_coordinates(s, cx.mol.atom_count())
        .map_err(JsValue::from_str)?
        .map(|points| {
            format!(
                "[{}]",
                points
                    .iter()
                    .map(|p| format!("[{},{},{}]", p.x, p.y, p.z))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        })
        .unwrap_or_else(|| "null".into());
    let wedges = chematic_smiles::cx::cx_wedges(s, &cx.mol)
        .map_err(JsValue::from_str)?
        .iter()
        .map(|w| format!("[{},{},{}]", w.atom.0, w.bond.0, w.up))
        .collect::<Vec<_>>()
        .join(",");
    let values = chematic_smiles::cx::cx_atom_values(s, cx.mol.atom_count())
        .map_err(JsValue::from_str)?
        .map(|values| json_option_string_array(&values))
        .unwrap_or_else(|| "null".into());
    let atom_props = cx
        .atom_props
        .iter()
        .map(|p| {
            format!(
                r#"{{"atom":{},"key":"{}","value":"{}"}}"#,
                p.atom.0,
                escape_json_string(&p.key),
                escape_json_string(&p.value)
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let zero_bonds = cx
        .mol
        .bonds()
        .filter_map(|(bidx, bond)| {
            (bond.order == chematic_core::BondOrder::Zero).then_some(bidx.0.to_string())
        })
        .collect::<Vec<_>>()
        .join(",");
    let waves = cx
        .wavy_bonds
        .iter()
        .zip(origins)
        .map(|(bond, atom)| {
            format!(
                "[{},{}]",
                bond.0,
                atom.map_or("null".to_owned(), |a| a.0.to_string())
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    Ok(format!(
        r#"{{"smiles":"{}","cxsmiles":"{}","atomCount":{},"bondCount":{},"atomLabels":{},"atomProps":[{}],"atomRadicals":{},"zeroBonds":[{}],"wavyBonds":[{}],"coordinates":{},"wedges":[{}],"atomValues":{}}}"#,
        escape_json_string(&chematic_smiles::write(&cx.mol)),
        escape_json_string(&chematic_smiles::write_cxsmiles(&cx)),
        cx.mol.atom_count(),
        cx.mol.bond_count(),
        json_option_string_array(&cx.atom_labels),
        atom_props,
        json_option_u8_array(&cx.atom_radicals),
        zero_bonds,
        waves,
        coordinates,
        wedges,
        values
    ))
}

/// Normalize supported wavy pairs; rejects metadata the checked writer cannot preserve.
/// Atom values, coordinates, zero and dative bonds, supported wedges and atom stereo groups are retained.
/// Unknown field classes are rejected; not all known-field payloads are validated.
#[wasm_bindgen]
pub fn normalize_cxsmiles_wavy_checked(s: &str) -> Result<String, JsValue> {
    enforce_wasm_input_len("cxsmiles", s)?;
    chematic_smiles::cx::cx_validate_known_fields(s).map_err(JsValue::from_str)?;
    let (cx, origins) = chematic_smiles::cx::parse_cxsmiles_with_wavy_origins(s)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    enforce_wasm_molecule_size(&cx.mol)?;
    chematic_smiles::cx::cx_validate_atom_metadata(s, cx.mol.atom_count())
        .map_err(JsValue::from_str)?;
    chematic_smiles::cx::cx_validate_bond_fields(s, &cx.mol).map_err(JsValue::from_str)?;
    let coordinates =
        chematic_smiles::cx::cx_coordinates(s, cx.mol.atom_count()).map_err(JsValue::from_str)?;
    let wedges = chematic_smiles::cx::cx_wedges(s, &cx.mol).map_err(JsValue::from_str)?;
    chematic_smiles::cx::cx_validate_stereo_groups(s, &cx.mol).map_err(JsValue::from_str)?;
    let values =
        chematic_smiles::cx::cx_atom_values(s, cx.mol.atom_count()).map_err(JsValue::from_str)?;
    chematic_smiles::cx::write_cxsmiles_with_atom_values(
        &cx,
        &origins,
        coordinates.as_deref(),
        &wedges,
        values.as_deref(),
    )
    .map_err(JsValue::from_str)
}

/// Parse and re-serialize CXSMILES, preserving supported CX metadata.
/// Returns error if atom count exceeds 10,000.
#[wasm_bindgen]
pub fn normalize_cxsmiles(s: &str) -> Result<String, JsValue> {
    let cx = chematic_smiles::parse_cxsmiles(s).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if cx.mol.atom_count() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str(&format!(
            "Molecule exceeds maximum atom count ({} > {})",
            cx.mol.atom_count(),
            WASM_MAX_ATOMS
        )));
    }
    Ok(chematic_smiles::write_cxsmiles(&cx))
}
