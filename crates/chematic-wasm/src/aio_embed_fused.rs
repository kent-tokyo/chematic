//! Opt-in fused interpolation for experimental v4 embedding.
use crate::rdkit_compat::{MAX_ALIGNMENT_ITERATIONS, chemistry_error, js_error, validate_3d_size};
use crate::{MolHandle, bounded_json_string};
use chematic_3d::rdkit_embed::aio_base_field::AioGradientMode;
use chematic_3d::rdkit_embed::{RdkitEmbedOptions, etkdg_v4_aio_embed_molecule_fused_distances};
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
impl MolHandle {
    /// Experimental v4 with fused distance interpolation. It can produce
    /// different conformers from `etkdg_v4_aio_embed_json`; the pinned native
    /// RDKit macOS arm64 wheel uses fused interpolation. Other platforms and
    /// general conformer quality remain unverified. One explicit-H fragment,
    /// at most 512 atoms, and one conformer are supported.
    pub fn etkdg_v4_aio_embed_fused_json(
        &self,
        random_seed: i32,
        max_iterations: u32,
        corrected_gradient: bool,
    ) -> Result<String, JsValue> {
        validate_3d_size(self)?;
        if max_iterations > MAX_ALIGNMENT_ITERATIONS {
            return Err(js_error(
                "rdkit_embed_limit",
                format!("max_iterations must not exceed {MAX_ALIGNMENT_ITERATIONS}"),
            ));
        }
        let options = RdkitEmbedOptions {
            random_seed,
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
        let output = etkdg_v4_aio_embed_molecule_fused_distances(&self.inner, &options, mode)
            .map_err(chemistry_error)?;
        let coordinates = output.coordinates.ok_or_else(|| {
            js_error(
                "etkdg_v4_aio_failed",
                "ETKDGv4 all-in-one embedding failed: attempt limit exhausted",
            )
        })?;
        bounded_json_string(&coordinates)
    }
}
