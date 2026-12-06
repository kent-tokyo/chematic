//! Explicit returned-position diagnostics for RDKit-compatible UFF optimization.
use serde::Serialize;
use wasm_bindgen::prelude::*;

use crate::{
    MolHandle, WASM_MAX_JSON_STRING_BYTES, bounded_json_string, enforce_wasm_molecule_size,
};

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct UffReport {
    status: i32,
    cached_energy: f64,
    energy_at_position: f64,
    max_abs_gradient: f64,
    coordinates: Vec<[f64; 3]>,
}

#[wasm_bindgen]
impl MolHandle {
    /// Optimize explicit-H UFF and report both cached and returned-position energy.
    /// `status == 0` is not a certificate of a small final gradient or a minimum.
    /// The gradient is raw kcal/mol/Å, evaluated in the initial-coordinate field.
    /// Accepts at most 512 atoms, 10,000 iterations and 100,000 JSON bytes.
    pub fn rdkit_uff_optimize_report_json(
        &self,
        coords_json: &str,
        max_iters: u32,
        vdw_thresh: f64,
        ignore_interfrag_interactions: bool,
    ) -> Result<String, JsValue> {
        enforce_wasm_molecule_size(&self.inner)?;
        if self.inner.atom_count() > 512
            || max_iters > 10_000
            || coords_json.len() > WASM_MAX_JSON_STRING_BYTES
        {
            return Err(JsValue::from_str(
                "UFF report input exceeds resource limits",
            ));
        }
        if !vdw_thresh.is_finite() || vdw_thresh <= 0.0 {
            return Err(JsValue::from_str("vdw_thresh must be finite and positive"));
        }
        let coords: Vec<[f64; 3]> =
            serde_json::from_str(coords_json).map_err(|e| JsValue::from_str(&e.to_string()))?;
        if coords.len() != self.inner.atom_count()
            || coords.iter().flatten().any(|x| !x.is_finite())
        {
            return Err(JsValue::from_str("invalid UFF coordinates"));
        }
        if !chematic_ff::rdkit_uff::rdkit_uff_has_all_params(&self.inner) {
            return Err(JsValue::from_str("UFF is missing parameters"));
        }
        let field = chematic_ff::rdkit_uff::RdkitUffField::new(
            &self.inner,
            &coords,
            vdw_thresh,
            ignore_interfrag_interactions,
        );
        let mut pos = coords.as_flattened().to_vec();
        let report = field
            .optimize_with_report(&mut pos, max_iters)
            .map_err(JsValue::from_str)?;
        bounded_json_string(&UffReport {
            status: report.status,
            cached_energy: report.cached_energy,
            energy_at_position: report.energy_at_position,
            max_abs_gradient: report.max_abs_gradient,
            coordinates: pos.chunks(3).map(|v| [v[0], v[1], v[2]]).collect(),
        })
    }
}
