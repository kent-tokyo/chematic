//! Bounded trajectory analysis exposed to JavaScript.
use wasm_bindgen::prelude::*;

fn coords(input: &str) -> Result<Vec<[f64; 3]>, JsValue> {
    if input.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("coordinate JSON exceeds byte limit"));
    }
    let positions: Vec<[f64; 3]> = serde_json::from_str(input)
        .map_err(|e| JsValue::from_str(&format!("invalid coordinates: {e}")))?;
    if positions.len() > crate::WASM_MAX_ATOMS {
        return Err(JsValue::from_str("atom count exceeds limit"));
    }
    Ok(positions)
}
fn error(value: chematic_trajectory::Error) -> JsValue {
    JsValue::from_str(&format!("trajectory analysis: {value:?}"))
}

/// Map PDB ATOM/HETATM source rows to explicit trajectory indices.
/// Both row arguments are JSON arrays of zero-based indices. The caller must
/// verify that the supplied row mapping matches the trajectory atom order.
#[wasm_bindgen]
pub fn trajectory_pdb_selection_json(
    pdb: &str,
    selected_rows_json: &str,
    frame_to_row_json: &str,
    allow_metadata_loss: bool,
) -> Result<String, JsValue> {
    if [pdb, selected_rows_json, frame_to_row_json]
        .iter()
        .any(|value| value.len() > crate::WASM_MAX_INPUT_BYTES)
    {
        return Err(JsValue::from_str("PDB or mapping exceeds byte limit"));
    }
    let parse_rows = |text: &str| -> Result<Vec<usize>, JsValue> {
        let rows: Vec<usize> = serde_json::from_str(text)
            .map_err(|e| JsValue::from_str(&format!("invalid row array: {e}")))?;
        if rows.len() > crate::WASM_MAX_ATOMS {
            return Err(JsValue::from_str("trajectory mapping exceeds atom limit"));
        }
        Ok(rows)
    };
    let selected_rows = parse_rows(selected_rows_json)?;
    let frame_to_row = parse_rows(frame_to_row_json)?;
    let limits = chematic_mol::PdbSelectionLimits {
        max_input_bytes: crate::WASM_MAX_INPUT_BYTES,
        max_atoms: crate::WASM_MAX_ATOMS,
        ..Default::default()
    };
    let report = chematic_mol::select_pdb_atoms_with_limits(
        pdb,
        Some(&selected_rows),
        allow_metadata_loss,
        &limits,
    )
    .map_err(|e| JsValue::from_str(&format!("PDB selection: {e}")))?;
    let mapping = chematic_trajectory::topology::MappedSelection::from_pdb(&report, &frame_to_row)
        .map_err(|e| JsValue::from_str(&format!("trajectory mapping: {e:?}")))?;
    Ok(serde_json::json!({
        "frame_indices": mapping.frame_indices(),
        "source_rows": mapping.source_rows(),
    })
    .to_string())
}

/// Online population RMSF. Align and unwrap frames before pushing.
#[wasm_bindgen]
pub struct TrajectoryRmsf {
    inner: chematic_trajectory::RmsfAccumulator,
}
#[wasm_bindgen]
impl TrajectoryRmsf {
    /// Construct an accumulator for 1..=10,000 atoms.
    #[wasm_bindgen(constructor)]
    pub fn new(atom_count: usize) -> Result<TrajectoryRmsf, JsValue> {
        if atom_count == 0 || atom_count > crate::WASM_MAX_ATOMS {
            return Err(JsValue::from_str("invalid atom count"));
        }
        Ok(Self {
            inner: chematic_trajectory::RmsfAccumulator::new(atom_count),
        })
    }
    /// Add one frame encoded as a JSON array of [x, y, z] arrays.
    pub fn push(&mut self, positions_json: &str) -> Result<(), JsValue> {
        self.inner.push(&coords(positions_json)?).map_err(error)
    }
    /// Number of accepted frames, represented as JavaScript BigInt.
    pub fn frame_count(&self) -> u64 {
        self.inner.frame_count()
    }
    /// Population RMSF as a JSON array, in the coordinate input units.
    pub fn rmsf_json(&self) -> Result<String, JsValue> {
        serde_json::to_string(&self.inner.rmsf().map_err(error)?)
            .map_err(|e| JsValue::from_str(&e.to_string()))
    }
}

/// Proper-rotation RMSD; both fitting and scoring use the selected indices.
#[wasm_bindgen]
pub fn trajectory_aligned_rmsd(
    reference_json: &str,
    mobile_json: &str,
    selection_json: &str,
) -> Result<f64, JsValue> {
    if selection_json.len() > crate::WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str("selection JSON exceeds byte limit"));
    }
    let selection: Vec<usize> = serde_json::from_str(selection_json)
        .map_err(|e| JsValue::from_str(&format!("invalid selection: {e}")))?;
    if selection.len() > crate::WASM_MAX_ATOMS {
        return Err(JsValue::from_str("selection exceeds atom limit"));
    }
    chematic_trajectory::aligned_rmsd(&coords(reference_json)?, &coords(mobile_json)?, &selection)
        .map(|result| result.rmsd)
        .map_err(error)
}
