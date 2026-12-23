//! Volumetric grid bindings: XSF, Cube, MRC, OpenDX and DelPhi.

use super::*;

// ===========================================================================
// Gaussian Cube + OpenDX (share chematic_mol::VolumetricGrid)
// ===========================================================================

pub(super) fn grid_units_str(u: chematic_mol::GridUnits) -> &'static str {
    match u {
        chematic_mol::GridUnits::Bohr => "bohr",
        chematic_mol::GridUnits::Angstrom => "angstrom",
    }
}

fn grid_units_from_str(s: &str) -> Result<chematic_mol::GridUnits, String> {
    match s {
        "bohr" => Ok(chematic_mol::GridUnits::Bohr),
        "angstrom" => Ok(chematic_mol::GridUnits::Angstrom),
        other => Err(format!(
            "unknown units '{other}' (expected 'bohr' or 'angstrom')"
        )),
    }
}

fn grid_atom_to_json(a: &chematic_mol::GridAtom) -> serde_json::Value {
    serde_json::json!({
        "element": a.element.symbol(),
        "charge": a.charge,
        "position": a.position,
    })
}

fn grid_atom_from_json(v: &serde_json::Value) -> Result<chematic_mol::GridAtom, String> {
    let element = element_from_symbol(&jstr(v, "element")?)?;
    let charge = jf64(v, "charge")?;
    let position: [f64; 3] = serde_json::from_value(jget(v, "position")?.clone())
        .map_err(|e| format!("invalid 'position': {e}"))?;
    Ok(chematic_mol::GridAtom {
        element,
        charge,
        position,
    })
}

fn volumetric_grid_to_json(g: &chematic_mol::VolumetricGrid) -> serde_json::Value {
    serde_json::json!({
        "origin": g.origin,
        "axes": g.axes,
        "shape": g.shape,
        "values": g.values,
        "atoms": g.atoms.iter().map(grid_atom_to_json).collect::<Vec<_>>(),
        "units": grid_units_str(g.units),
    })
}

fn volumetric_grid_from_json_str(text: &str) -> Result<chematic_mol::VolumetricGrid, String> {
    let v: serde_json::Value =
        serde_json::from_str(text).map_err(|e| format!("invalid grid JSON: {e}"))?;
    let origin: [f64; 3] = serde_json::from_value(jget(&v, "origin")?.clone())
        .map_err(|e| format!("invalid 'origin': {e}"))?;
    let axes: [[f64; 3]; 3] = serde_json::from_value(jget(&v, "axes")?.clone())
        .map_err(|e| format!("invalid 'axes': {e}"))?;
    let shape: [usize; 3] = serde_json::from_value(jget(&v, "shape")?.clone())
        .map_err(|e| format!("invalid 'shape': {e}"))?;
    let values: Vec<f64> = serde_json::from_value(jget(&v, "values")?.clone())
        .map_err(|e| format!("invalid 'values': {e}"))?;
    let atoms = match v.get("atoms") {
        Some(serde_json::Value::Array(arr)) => arr
            .iter()
            .map(grid_atom_from_json)
            .collect::<Result<Vec<_>, _>>()?,
        _ => Vec::new(),
    };
    let units = grid_units_from_str(v.get("units").and_then(|x| x.as_str()).unwrap_or("bohr"))?;
    Ok(chematic_mol::VolumetricGrid {
        origin,
        axes,
        shape,
        values,
        atoms,
        units,
    })
}

/// Extract one indexed XSF/AXSF 3D grid into the Cube grid JSON shape.
/// Structures, animation and labels remain in the XSF document, not the grid.
#[wasm_bindgen]
pub fn xsf_grid_json(text: &str, grid_index: usize) -> Result<String, JsValue> {
    check_input_len("XSF input", text)?;
    let limits = chematic_mol::xsf::XsfLimits {
        max_input_bytes: WASM_MAX_INPUT_BYTES,
        max_atoms: WASM_MAX_ATOMS,
        max_frames: WASM_MAX_BATCH_ITEMS,
    };
    let record = chematic_mol::xsf::parse_xsf_with_limits(text, &limits)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let grids = chematic_mol::xsf_grid::extract_xsf_grids(
        &record,
        chematic_mol::xsf_grid::XsfGridLimits {
            max_grids: 16,
            max_points_per_grid: 1_000_000,
            max_total_points: 1_000_000,
        },
    )
    .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let grid = grids
        .into_iter()
        .nth(grid_index)
        .ok_or_else(|| JsValue::from_str("XSF grid index out of range"))?;
    to_json_string(&volumetric_grid_to_json(&grid.grid))
}

/// Parse a Gaussian Cube file and return a `MolHandle` (topology only --
/// element list, no bonds; Cube carries no bond table). Use
/// [`cube_grid_json`] to recover coordinates, the scalar field, and the
/// grid geometry.
#[wasm_bindgen]
pub fn mol_from_cube(text: &str) -> Result<MolHandle, JsValue> {
    check_input_len("cube input", text)?;
    let grid = chematic_mol::parse_cube_with_limits(text, &wasm_cube_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let (mol, _coords) = grid.to_molecule();
    mol_handle_from_molecule(mol)
}

/// Parse a Gaussian Cube file and return its full [`chematic_mol::VolumetricGrid`]
/// as JSON: `{"origin":[x,y,z],"axes":[[..],[..],[..]],"shape":[nx,ny,nz],
/// "values":[...flat, row-major third-axis-fastest...],
/// "atoms":[{"element":"C","charge":6.0,"position":[x,y,z]}],
/// "units":"bohr"|"angstrom"}`. See module docs for the perf tradeoff of a
/// full `values` JSON round trip on a large grid.
#[wasm_bindgen]
pub fn cube_grid_json(text: &str) -> Result<String, JsValue> {
    check_input_len("cube input", text)?;
    let grid = chematic_mol::parse_cube_with_limits(text, &wasm_cube_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    to_json_string(&volumetric_grid_to_json(&grid))
}

/// Parse an MRC2014 scalar map (modes 0, 1, 2 and 6) into the same grid
/// JSON shape as [`cube_grid_json`]. The caller must choose `header` or
/// `start_indices` for the origin; original header metadata is discarded.
/// Input is limited to `WASM_MAX_INPUT_BYTES` and one million grid points.
#[wasm_bindgen]
pub fn mrc_grid_json(bytes: &[u8], origin_policy: &str) -> Result<String, JsValue> {
    use chematic_mol::mrc::{OriginPolicy, parse_mrc};
    let policy = match origin_policy {
        "header" => OriginPolicy::HeaderOrigin,
        "start_indices" => OriginPolicy::StartIndices,
        _ => {
            return Err(JsValue::from_str(
                "origin_policy must be 'header' or 'start_indices'",
            ));
        }
    };
    let doc = parse_mrc(bytes, policy, WASM_MAX_INPUT_BYTES, 1_000_000)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    to_json_string(&volumetric_grid_to_json(&doc.grid))
}

/// Write a grid (in the JSON shape [`cube_grid_json`] returns) as a
/// Gaussian Cube file.
#[wasm_bindgen]
pub fn write_cube_json(grid_json: &str) -> Result<String, JsValue> {
    check_json_len("cube grid JSON", grid_json)?;
    let grid = volumetric_grid_from_json_str(grid_json).map_err(|e| JsValue::from_str(&e))?;
    chematic_mol::write_cube(&grid).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Parse an OpenDX (APBS scalar-field subset) file and return its full
/// [`chematic_mol::VolumetricGrid`] as JSON (same shape as
/// [`cube_grid_json`]; `atoms` is always empty -- OpenDX has no atom
/// section). No `mol_from_opendx` is provided: an OpenDX grid never carries
/// atoms, so a `MolHandle` from one would always be empty and is not a
/// useful binding.
#[wasm_bindgen]
pub fn opendx_grid_json(text: &str) -> Result<String, JsValue> {
    check_input_len("OpenDX input", text)?;
    let grid = chematic_mol::parse_opendx_with_limits(text, &wasm_opendx_limits())
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    to_json_string(&volumetric_grid_to_json(&grid))
}

/// Write a grid as an OpenDX file. Fails closed for a
/// [`chematic_mol::GridUnits::Bohr`]-tagged grid (OpenDX has no unit tag of
/// its own and is universally read back as Ångström -- see
/// `chematic_mol::opendx`'s module docs) and for a grid carrying any atoms
/// (OpenDX has no atom section). Use [`write_opendx_lossy_json`] to opt
/// into an explicit Bohr->Ångström conversion instead of failing.
#[wasm_bindgen]
pub fn write_opendx_json(grid_json: &str) -> Result<String, JsValue> {
    check_json_len("OpenDX grid JSON", grid_json)?;
    let grid = volumetric_grid_from_json_str(grid_json).map_err(|e| JsValue::from_str(&e))?;
    chematic_mol::write_opendx(&grid).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Like [`write_opendx_json`], but a [`chematic_mol::GridUnits::Bohr`] grid
/// has its `origin`/`axes` explicitly converted to Ångström rather than
/// rejected (`values` -- the scalar-field samples themselves -- are never
/// rescaled; see `write_opendx_lossy`'s doc comment). Still fails for a
/// grid carrying any atoms.
#[wasm_bindgen]
pub fn write_opendx_lossy_json(grid_json: &str) -> Result<String, JsValue> {
    check_json_len("OpenDX grid JSON", grid_json)?;
    let grid = volumetric_grid_from_json_str(grid_json).map_err(|e| JsValue::from_str(&e))?;
    chematic_mol::write_opendx_lossy(&grid).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Read a bounded DelPhi/GRASP binary PHI map as volumetric-grid JSON.
/// The original labels and scalar quantity are not represented by the grid.
#[wasm_bindgen]
pub fn delphi_phi_grid_json(bytes: &[u8]) -> Result<String, JsValue> {
    let doc = chematic_mol::delphi_phi::parse_delphi_phi(bytes, WASM_MAX_INPUT_BYTES, 1_000_000)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    to_json_string(&volumetric_grid_to_json(&doc.grid))
}
