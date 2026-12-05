//! Explicit-seed ensemble for experimental v4 embedding.
use crate::rdkit_compat::{
    MAX_ALIGNMENT_ITERATIONS, chemistry_error, js_error, parse_json, validate_3d_size,
};
use crate::{MolHandle, bounded_json_string};
use chematic_3d::rdkit_embed::aio_base_field::AioGradientMode;
use chematic_3d::rdkit_embed::{RdkitEmbedOptions, etkdg_v4_aio_embed_seeds};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
impl MolHandle {
    /// JSON array of results in seed order. Each entry is coordinates or null
    /// when that seed exhausts its attempts. At most 64 nonnegative i32 seeds
    /// and 512 atoms are supported; no ranking or RMS pruning is performed.
    pub fn etkdg_v4_aio_embed_seeds_json(
        &self,
        seeds_json: &str,
        max_iterations: u32,
        corrected_gradient: bool,
        fused_distances: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "rdkit_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let seeds: Vec<i32> = parse_json(seeds_json, "seeds")?;
        if seeds.len() > 64 {
            return Err(js_error(
                "rdkit_embed_limit",
                "at most 64 seeds are allowed",
            ));
        }
        let options = RdkitEmbedOptions {
            max_iterations,
            et_version: 4,
            use_small_ring_torsions: true,
            ..Default::default()
        };
        let mode = if corrected_gradient {
            AioGradientMode::Corrected
        } else {
            AioGradientMode::RdkitCompatible
        };
        let output = etkdg_v4_aio_embed_seeds(&self.inner, &seeds, &options, mode, fused_distances)
            .map_err(chemistry_error)?;
        let coords: Vec<_> = output
            .into_iter()
            .map(|result| result.coordinates)
            .collect();
        bounded_json_string(&coords)
    }
}
