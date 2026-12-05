//! Opt-in experimental ETKDGv4 all-in-one embedding.
use super::identity_helpers::map_rdkit_embed_error;
use super::*;
use chematic_3d::rdkit_embed::aio_base_field::AioGradientMode;
use chematic_3d::rdkit_embed::{
    RdkitEmbedOptions, etkdg_v4_aio_embed_molecule, etkdg_v4_aio_embed_molecule_fused_distances,
    etkdg_v4_aio_embed_seeds,
};
use pyo3::exceptions::PyRuntimeError;

#[pymethods]
impl Mol {
    /// Generate independent experimental ETKDGv4 conformers for explicit
    /// nonnegative seeds, sharing molecular preparation. Results stay in seed
    /// order; None means that seed exhausted its attempt limit. Duplicate
    /// seeds are repeated. No MMFF optimization, ranking or RMS pruning is
    /// performed. Coordinates may vary across builds and platforms.
    #[pyo3(signature = (seeds, *, max_iterations = 0, use_small_ring_torsions = true,
                        use_macrocycle_torsions = true, enforce_chirality = true,
                        corrected_gradient = false, fused_distances = false))]
    #[allow(clippy::too_many_arguments)]
    fn etkdg_v4_aio_embed_seeds(
        &self,
        py: Python<'_>,
        seeds: Vec<i32>,
        max_iterations: u32,
        use_small_ring_torsions: bool,
        use_macrocycle_torsions: bool,
        enforce_chirality: bool,
        corrected_gradient: bool,
        fused_distances: bool,
    ) -> PyResult<Vec<Option<Vec<[f64; 3]>>>> {
        let options = RdkitEmbedOptions {
            max_iterations,
            et_version: 4,
            use_small_ring_torsions,
            use_macrocycle_torsions,
            enforce_chirality,
            ..Default::default()
        };
        let mode = if corrected_gradient {
            AioGradientMode::Corrected
        } else {
            AioGradientMode::RdkitCompatible
        };
        let mol = self.inner.clone();
        py.detach(move || etkdg_v4_aio_embed_seeds(&mol, &seeds, &options, mode, fused_distances))
            .map(|results| {
                results
                    .into_iter()
                    .map(|result| result.coordinates)
                    .collect()
            })
            .map_err(map_rdkit_embed_error)
    }

    /// Generate one seeded conformer with experimental ETKDGv4 all-in-one
    /// minimization. Call on an explicit-hydrogen molecule with one fragment.
    /// Coordinates and success can vary across builds and platforms. This
    /// opt-in method does not support coordinate maps, internal constraints or
    /// multiple conformers; it does not establish general RDKit parity.
    /// Raises RuntimeError when the attempt limit is exhausted and ValueError
    /// for unsupported input. Corrected gradients and fused distance sampling
    /// are opt-in; fused sampling can substantially change coordinates.
    #[pyo3(signature = (*, random_seed = 42, max_iterations = 0, use_small_ring_torsions = true,
                        use_macrocycle_torsions = true, enforce_chirality = true,
                        corrected_gradient = false, fused_distances = false))]
    #[allow(clippy::too_many_arguments)]
    fn etkdg_v4_aio_embed(
        &self,
        py: Python<'_>,
        random_seed: i32,
        max_iterations: u32,
        use_small_ring_torsions: bool,
        use_macrocycle_torsions: bool,
        enforce_chirality: bool,
        corrected_gradient: bool,
        fused_distances: bool,
    ) -> PyResult<Vec<[f64; 3]>> {
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            et_version: 4,
            use_small_ring_torsions,
            use_macrocycle_torsions,
            enforce_chirality,
            ..Default::default()
        };
        let mode = if corrected_gradient {
            AioGradientMode::Corrected
        } else {
            AioGradientMode::RdkitCompatible
        };
        let mol = self.inner.clone();
        let result = py.detach(move || {
            if fused_distances {
                etkdg_v4_aio_embed_molecule_fused_distances(&mol, &options, mode)
            } else {
                etkdg_v4_aio_embed_molecule(&mol, &options, mode)
            }
        });
        result
            .map_err(map_rdkit_embed_error)?
            .coordinates
            .ok_or_else(|| {
                PyRuntimeError::new_err(
                    "ETKDGv4 all-in-one embedding failed: attempt limit exhausted",
                )
            })
    }
}
