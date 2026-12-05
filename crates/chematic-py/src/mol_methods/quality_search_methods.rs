use super::*;
use crate::mol_methods::identity_helpers::PyRdkitMmffConformer;

#[pymethods]
impl Mol {
    /// Compare two ETKDG/MMFF94 ensembles and retain the lowest finite-energy
    /// candidate plus converged candidates from both runs. The second uses the
    /// corrected gradient when relevant; otherwise two additional runs use
    /// new seeds. A fourth seed batch runs only when the third lowers the
    /// best energy by more than 0.01 kcal/mol. This spends roughly twice to
    /// four times the candidate work, with up to three optional MMFF retries.
    /// Set both retry parameters to continue up to `retry_candidates`
    /// unfinished conformers for `retry_max_iters` additional MMFF steps.
    /// Retried coordinates must preserve declared stereo; untouched initial
    /// candidates are not checked by this method. Output order is unchanged,
    /// so the lowest energy may no longer be first. Set `diversity_rmsd` to
    /// prefer distinct fixed-index heavy-atom geometries at selection time.
    /// It does not account for atom symmetry, and retries can merge basins.
    /// Set `gradient_tolerance` to check status-0 results using a fresh MMFF
    /// gradient before and after retries, demoting failures to status 1.
    /// Each candidate batch is also checked before ranking; the lowest
    /// finite-energy candidate is retained even if unfinished.
    /// Enhanced stereo groups raise ValueError; initial conformers are not
    /// certified by the stereo check applied to retry candidates.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0,
                        max_mmff_iters = 200, retry_max_iters = 0, retry_candidates = 0, diversity_rmsd = 0.0, gradient_tolerance = None))]
    #[allow(clippy::too_many_arguments)] // PyO3 exposes independent keyword-only controls.
    fn etkdg_embed_multiple_confs_mmff_best_gradient(
        &self,
        py: Python<'_>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        retry_max_iters: u32,
        retry_candidates: usize,
        diversity_rmsd: f64,
        gradient_tolerance: Option<f64>,
    ) -> PyResult<Vec<PyRdkitMmffConformer>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_best_gradient_checked_with_retry,
            etkdg_embed_multiple_confs_mmff_best_gradient_diverse_with_retry,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        py.detach(move || {
            if let Some(threshold) = gradient_tolerance {
                etkdg_embed_multiple_confs_mmff_best_gradient_checked_with_retry(
                    &mol,
                    num_confs,
                    &options,
                    max_mmff_iters,
                    retry_max_iters,
                    retry_candidates,
                    diversity_rmsd,
                    threshold,
                )
            } else {
                etkdg_embed_multiple_confs_mmff_best_gradient_diverse_with_retry(
                    &mol,
                    num_confs,
                    &options,
                    max_mmff_iters,
                    retry_max_iters,
                    retry_candidates,
                    diversity_rmsd,
                )
            }
        })
        .map(|conformers| {
            conformers
                .into_iter()
                .map(|conformer| (conformer.status, conformer.energy, conformer.coords))
                .collect()
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Extend the quality profile with up to 48 MMFF94 minimizations of
    /// ±120-degree moves around the best converged conformer's rotatable
    /// bonds. A move is retained only if it converges, lowers energy, and
    /// preserves declared stereochemistry. `candidate_confs` may exceed the
    /// returned count to spend a larger, explicit seed-search budget. When
    /// enlarged, both pool sizes are searched and the original pool's lowest
    /// finite energy is retained for selection, at additional computational cost.
    /// `gradient_tolerance` checks apparent convergence before selection and
    /// for each torsion trial; it does not guarantee geometry or stereo quality.
    /// The checked mode rejects molecules with enhanced stereo groups.
    /// Enhanced stereo groups raise ValueError; initial conformers are not
    /// certified by the stereo check applied to retry candidates.
    #[pyo3(signature = (num_confs, *, random_seed = 42, max_iterations = 0,
                        max_mmff_iters = 200, candidate_confs = None, gradient_tolerance = None))]
    #[allow(clippy::too_many_arguments)] // PyO3 exposes independent keyword-only controls.
    fn etkdg_embed_multiple_confs_mmff_torsion_search(
        &self,
        py: Python<'_>,
        num_confs: usize,
        random_seed: i32,
        max_iterations: u32,
        max_mmff_iters: u32,
        candidate_confs: Option<usize>,
        gradient_tolerance: Option<f64>,
    ) -> PyResult<Vec<PyRdkitMmffConformer>> {
        use chematic_3d::rdkit_embed::{
            RdkitEmbedOptions, etkdg_embed_multiple_confs_mmff_torsion_search_with_pool,
            etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked,
        };
        let options = RdkitEmbedOptions {
            random_seed,
            max_iterations,
            ..Default::default()
        };
        let mol = self.inner.clone();
        py.detach(move || {
            if let Some(limit) = gradient_tolerance {
                etkdg_embed_multiple_confs_mmff_torsion_search_with_pool_checked(
                    &mol,
                    num_confs,
                    candidate_confs.unwrap_or(num_confs),
                    &options,
                    max_mmff_iters,
                    limit,
                )
            } else {
                etkdg_embed_multiple_confs_mmff_torsion_search_with_pool(
                    &mol,
                    num_confs,
                    candidate_confs.unwrap_or(num_confs),
                    &options,
                    max_mmff_iters,
                )
            }
        })
        .map(|conformers| {
            conformers
                .into_iter()
                .map(|conformer| (conformer.status, conformer.energy, conformer.coords))
                .collect()
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }
}
