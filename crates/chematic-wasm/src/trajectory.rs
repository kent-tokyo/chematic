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
