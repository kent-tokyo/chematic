//! Opt-in bounded terminal-ligand recovery from UFF short-angle stalls.
use crate::{
    MolHandle, WASM_MAX_JSON_STRING_BYTES, bounded_json_string, enforce_wasm_molecule_size,
};
use serde::Serialize;
use wasm_bindgen::prelude::*;

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Diagnostic {
    status: i32,
    cached_energy: f64,
    energy_at_position: f64,
    max_abs_gradient: f64,
}
impl From<chematic_ff::rdkit_uff::RdkitUffOptimizationReport> for Diagnostic {
    fn from(r: chematic_ff::rdkit_uff::RdkitUffOptimizationReport) -> Self {
        Self {
            status: r.status,
            cached_energy: r.cached_energy,
            energy_at_position: r.energy_at_position,
            max_abs_gradient: r.max_abs_gradient,
        }
    }
}
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Output {
    baseline: Diagnostic,
    result: Diagnostic,
    coordinates: Vec<[f64; 3]>,
    attempts: usize,
    rescued: bool,
    passes_screen: bool,
}

#[wasm_bindgen]
impl MolHandle {
    /// Experimentally retry short-angle UFF stalls using terminal heavy-atom moves.
    /// Screened declared stereo and geometry are bounded diagnostics; unspecified
    /// stereo and physical conformer quality are not certified.
    pub fn uff_terminal_angle_rescue_json(
        &self,
        coords_json: &str,
        max_iters: u32,
        gradient_tolerance: f64,
        max_trials: usize,
    ) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        if coords_json.len() > WASM_MAX_JSON_STRING_BYTES {
            return Err(JsValue::from_str("coordinate JSON exceeds limit"));
        }
        let coords: Vec<[f64; 3]> =
            serde_json::from_str(coords_json).map_err(|e| JsValue::from_str(&e.to_string()))?;
        let report = chematic_3d::rdkit_embed::uff_terminal_angle_rescue(
            &self.inner,
            &coords,
            max_iters,
            gradient_tolerance,
            max_trials,
        )
        .map_err(|e| JsValue::from_str(&e))?;
        bounded_json_string(&Output {
            baseline: report.baseline.into(),
            result: report.result.into(),
            coordinates: report.coordinates,
            attempts: report.attempts,
            rescued: report.rescued,
            passes_screen: report.passes_screen,
        })
    }
}
