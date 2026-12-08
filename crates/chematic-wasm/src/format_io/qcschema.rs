use super::*;

// ===========================================================================
// QCSchema
// ===========================================================================

/// Parse a QCSchema `qcschema_molecule` JSON document and return a
/// `MolHandle` (topology + `atomic_numbers`-derived isotopes -- no bonds
/// unless the document's optional `connectivity` list is present, in which
/// case those bond orders are mapped onto the nearest
/// [`chematic_core::BondOrder`]). Use [`qcschema_molecule_coords_json`] to
/// recover coordinates (converted Bohr -> Å) plus molecular
/// charge/multiplicity, in the same atom order.
#[wasm_bindgen]
pub fn mol_from_qcschema_molecule(json: &str) -> Result<MolHandle, JsValue> {
    check_input_len("QCSchema molecule JSON", json)?;
    let qc = chematic_mol::parse_qcschema_molecule_with_limits(json, &wasm_qcschema_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let view = chematic_mol::qc_molecule_to_chematic(&qc)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    mol_handle_from_molecule(view.molecule)
}

/// Coordinates (Å) plus molecular charge/multiplicity from a QCSchema
/// `qcschema_molecule` document, in the SAME atom order
/// [`mol_from_qcschema_molecule`] returns topology for. Returns JSON
/// `{"coords":[[x,y,z],...],"molecular_charge":0.0,"molecular_multiplicity":1}`.
#[wasm_bindgen]
pub fn qcschema_molecule_coords_json(json: &str) -> Result<String, JsValue> {
    check_input_len("QCSchema molecule JSON", json)?;
    let qc = chematic_mol::parse_qcschema_molecule_with_limits(json, &wasm_qcschema_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let view = chematic_mol::qc_molecule_to_chematic(&qc)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let coords: Vec<[f64; 3]> = (0..view.molecule.atom_count())
        .map(|i| {
            let p = view.coords.get(chematic_core::AtomIdx(i as u32));
            [p.x, p.y, p.z]
        })
        .collect();
    let out = serde_json::json!({
        "coords": coords,
        "molecular_charge": view.molecular_charge,
        "molecular_multiplicity": view.molecular_multiplicity,
    });
    to_json_string(&out)
}

/// Serialize a `MolHandle` + coordinates (Å) + molecular charge/multiplicity
/// as a QCSchema `qcschema_molecule` JSON document (coordinates converted
/// to Bohr).
///
/// `coords_json`: `[[x,y,z],...]` (Å), same order and length as `mol`'s
/// atoms.
#[wasm_bindgen]
pub fn to_qcschema_molecule_json(
    mol: &MolHandle,
    coords_json: &str,
    charge: f64,
    multiplicity: i64,
) -> Result<String, JsValue> {
    check_json_len("coords_json", coords_json)?;
    let coords_flat: Vec<[f64; 3]> = serde_json::from_str(coords_json)
        .map_err(|e| JsValue::from_str(&format!("invalid coords_json: {e}")))?;
    let n = mol.inner.atom_count();
    if coords_flat.len() != n {
        return Err(JsValue::from_str(&format!(
            "coords_json has {} row(s), mol has {n} atom(s)",
            coords_flat.len()
        )));
    }
    let mut coords3d = chematic_core::Coords3D::new_zeroed(n);
    for (i, [x, y, z]) in coords_flat.into_iter().enumerate() {
        coords3d.set(
            chematic_core::AtomIdx(i as u32),
            chematic_core::Point3::new(x, y, z),
        );
    }
    let qc = chematic_mol::chematic_to_qc_molecule(&mol.inner, &coords3d, charge, multiplicity)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(chematic_mol::write_qcschema_molecule(&qc))
}

/// Parse a QCSchema `qcschema_input`/`qc_schema_input` JSON document
/// (molecule + driver + model + keywords) and re-emit it, validating and
/// canonicalizing field defaults in the process (e.g. a missing
/// `schema_name`/`schema_version` is filled in). Job-level fields
/// (`driver`, `model`, `keywords`, `protocols`, `extras`) are round-tripped
/// opaquely -- this binding validates/reformats the document; it does not
/// expose a separate JS-facing accessor for each field (out of scope for
/// this first pass, see module docs' "None of these formats carry a bond
/// table" section for the analogous molecule-centric scope choice made
/// elsewhere in this file).
#[wasm_bindgen]
pub fn qcschema_validate_atomic_input(json: &str) -> Result<String, JsValue> {
    check_input_len("QCSchema AtomicInput JSON", json)?;
    let input = chematic_mol::parse_atomic_input_with_limits(json, &wasm_qcschema_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(chematic_mol::write_atomic_input(&input))
}

/// Like [`qcschema_validate_atomic_input`], for a QCSchema
/// `qcschema_output`/`qc_schema_output` (`AtomicResult`) document.
#[wasm_bindgen]
pub fn qcschema_validate_atomic_result(json: &str) -> Result<String, JsValue> {
    check_input_len("QCSchema AtomicResult JSON", json)?;
    let result = chematic_mol::parse_atomic_result_with_limits(json, &wasm_qcschema_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    Ok(chematic_mol::write_atomic_result(&result))
}
