//! mmCIF and protein projection bindings.

use super::*;

// ===========================================================================
// mmCIF
// ===========================================================================

fn unit_cell_to_json(c: &chematic_mol::UnitCell) -> serde_json::Value {
    serde_json::json!({
        "a": c.a, "b": c.b, "c": c.c,
        "alpha": c.alpha, "beta": c.beta, "gamma": c.gamma,
    })
}

fn unit_cell_from_json(v: &serde_json::Value) -> Result<chematic_mol::UnitCell, String> {
    Ok(chematic_mol::UnitCell {
        a: jf64(v, "a")?,
        b: jf64(v, "b")?,
        c: jf64(v, "c")?,
        alpha: jf64(v, "alpha")?,
        beta: jf64(v, "beta")?,
        gamma: jf64(v, "gamma")?,
    })
}

fn mmcif_atom_to_json(a: &chematic_mol::MmcifAtomRecord) -> serde_json::Value {
    serde_json::json!({
        "group_pdb": a.group_pdb,
        "serial": a.serial,
        "element": a.element.symbol(),
        "atom_name": a.atom_name,
        "alt_loc": opt_char_json(a.alt_loc),
        "res_name": a.res_name,
        "chain_id": a.chain_id,
        "res_seq": a.res_seq,
        "label_seq_id": a.label_seq_id,
        "icode": opt_char_json(a.icode),
        "x": a.x, "y": a.y, "z": a.z,
        "occupancy": a.occupancy,
        "b_iso": a.b_iso,
        "formal_charge": a.formal_charge,
        "entity_id": a.entity_id,
        "model_num": a.model_num,
    })
}

fn mmcif_atom_from_json(v: &serde_json::Value) -> Result<chematic_mol::MmcifAtomRecord, String> {
    Ok(chematic_mol::MmcifAtomRecord {
        group_pdb: jstr(v, "group_pdb")?,
        serial: ji64(v, "serial")?,
        element: element_from_symbol(&jstr(v, "element")?)?,
        atom_name: jstr(v, "atom_name")?,
        alt_loc: jopt_char(v, "alt_loc")?,
        res_name: jstr(v, "res_name")?,
        chain_id: jstr(v, "chain_id")?,
        res_seq: ji64(v, "res_seq")?,
        label_seq_id: jopt_i64(v, "label_seq_id"),
        icode: jopt_char(v, "icode")?,
        x: jf64(v, "x")?,
        y: jf64(v, "y")?,
        z: jf64(v, "z")?,
        occupancy: jf64_or(v, "occupancy", 1.0),
        b_iso: jf64_or(v, "b_iso", 0.0),
        formal_charge: jopt_i64(v, "formal_charge").map(|x| x as i32),
        entity_id: jopt_str(v, "entity_id"),
        model_num: ji64_or(v, "model_num", 1) as i32,
    })
}

/// Parse an mmCIF file and return a `MolHandle` (topology only -- element
/// list, no bonds; mmCIF's `_atom_site` category carries no connectivity).
/// Includes every model's atoms if the file has more than one -- use
/// [`mmcif_to_json`] to get each atom's `model_num` for filtering. Use
/// [`mmcif_coords_json`] to recover coordinates in the same atom order.
#[wasm_bindgen]
pub fn mol_from_mmcif(text: &str) -> Result<MolHandle, JsValue> {
    check_input_len("mmCIF input", text)?;
    let result = chematic_mol::parse_mmcif_with_limits(text, &wasm_mmcif_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let (mol, _coords) = result.to_molecule();
    mol_handle_from_molecule(mol)
}

/// Cartesian coordinates from an mmCIF file, in the SAME atom order
/// [`mol_from_mmcif`] returns topology for. Returns JSON `[[x,y,z],...]`
/// (Å).
#[wasm_bindgen]
pub fn mmcif_coords_json(text: &str) -> Result<String, JsValue> {
    check_input_len("mmCIF input", text)?;
    let result = chematic_mol::parse_mmcif_with_limits(text, &wasm_mmcif_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let (_mol, coords) = result.to_molecule();
    to_json_string(&coords_tuples_to_json(&coords))
}

/// Parse an mmCIF file and return every `_atom_site` field (occupancy,
/// B-factor, chain/residue bookkeeping, formal charge, model number, ...),
/// the unit cell, space group, and any loop column this reader saw but
/// does not model, as JSON: `{"atoms":[{...}],"cell":{...}|null,
/// "space_group":"..."|null,"unhandled_columns":[...]}`. See
/// [`chematic_mol::MmcifAtomRecord`]'s doc comment for each atom field's
/// exact source column and defaulting rule.
#[wasm_bindgen]
pub fn mmcif_to_json(text: &str) -> Result<String, JsValue> {
    check_input_len("mmCIF input", text)?;
    let result = chematic_mol::parse_mmcif_with_limits(text, &wasm_mmcif_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let out = serde_json::json!({
        "atoms": result.atoms.iter().map(mmcif_atom_to_json).collect::<Vec<_>>(),
        "cell": result.cell.as_ref().map(unit_cell_to_json),
        "space_group": result.space_group,
        "unhandled_columns": result.unhandled_columns,
    });
    to_json_string(&out)
}

fn protein_projection_to_json(projection: &chematic_mol::ProteinProjection) -> serde_json::Value {
    serde_json::json!({
        "model_count": projection.model_count(),
        "chain_count": projection.chain_count(),
        "residue_count": projection.residue_count(),
        "atom_count": projection.atom_count(),
        "chains": projection.chains.iter().map(|chain| serde_json::json!({
            "model_number": chain.model_number,
            "id": chain.id,
            "sequence": chain.sequence(),
            "residues": chain.residues.iter().map(|residue| serde_json::json!({
                "name": residue.name,
                "sequence_number": residue.sequence_number,
                "insertion_code": residue.insertion_code.map(|value| value.to_string()),
                "canonical_one_letter_code": residue.canonical_one_letter_code.to_string(),
                "modified": residue.modified,
                "atoms": residue.atoms.iter().map(|atom| serde_json::json!({
                    "serial": atom.serial,
                    "name": atom.name,
                    "element": atom.element.symbol(),
                    "position": atom.position,
                    "occupancy": atom.occupancy,
                    "b_iso": atom.b_iso,
                    "alt_loc": atom.alt_loc.map(|value| value.to_string()),
                })).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
    })
}

/// Amino-acid-only PDB projection as stable JSON.
#[wasm_bindgen]
pub fn protein_from_pdb_json(text: &str) -> Result<String, JsValue> {
    check_input_len("PDB input", text)?;
    let limits = chematic_3d::PdbParseLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_line_bytes: WASM_MAX_JSON_STRING_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        max_models: 1_000,
    };
    let projection = chematic_mol::project_protein_from_pdb_with_limits(text, &limits)
        .map_err(|error| JsValue::from_str(&error.to_string()))?;
    to_json_string(&protein_projection_to_json(&projection))
}

/// Amino-acid-only mmCIF projection in the same schema as
/// [`protein_from_pdb_json`].
#[wasm_bindgen]
pub fn protein_from_mmcif_json(text: &str) -> Result<String, JsValue> {
    check_input_len("mmCIF input", text)?;
    let projection =
        chematic_mol::project_protein_from_mmcif_with_limits(text, &wasm_mmcif_limits())
            .map_err(|error| JsValue::from_str(&error.to_string()))?;
    to_json_string(&protein_projection_to_json(&projection))
}

/// Write an mmCIF file from atom records in the JSON shape
/// [`mmcif_to_json`]'s `"atoms"` array uses (a full record per atom, not
/// just element+coordinates -- mmCIF has no equivalent of "build from a
/// bare `MolHandle`", since occupancy/B-factor/chain/residue fields have no
/// source in a plain [`MolHandle`]).
///
/// `cell_json`: `"null"` or `{"a":...,"b":...,"c":...,"alpha":...,"beta":...,"gamma":...}`.
/// `space_group`: pass `""` for none.
/// Finite numeric fields retain their binary64 values without fixed decimal
/// rounding. This does not retain original spelling or uncertainty suffixes.
#[wasm_bindgen]
pub fn write_mmcif_json(
    records_json: &str,
    cell_json: &str,
    space_group: &str,
    data_block_name: &str,
) -> Result<String, JsValue> {
    let records = parse_json_value("mmCIF records JSON", records_json)?;
    let atoms: Vec<chematic_mol::MmcifAtomRecord> = bounded_array(&records, "records_json")
        .map_err(|e| JsValue::from_str(&e))?
        .iter()
        .map(mmcif_atom_from_json)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| JsValue::from_str(&e))?;

    let cell_value = parse_json_value("cell JSON", cell_json)?;
    let cell = if cell_value.is_null() {
        None
    } else {
        Some(unit_cell_from_json(&cell_value).map_err(|e| JsValue::from_str(&e))?)
    };
    let space_group_opt = if space_group.is_empty() {
        None
    } else {
        Some(space_group)
    };

    Ok(chematic_mol::write_mmcif(
        &atoms,
        cell.as_ref(),
        space_group_opt,
        data_block_name,
    ))
}
