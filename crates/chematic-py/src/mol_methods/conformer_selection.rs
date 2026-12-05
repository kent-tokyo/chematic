//! Energy-ordered RMS pruning of atom-ordered conformers.
use super::*;

#[pymethods]
impl Mol {
    /// Return input indices in ascending-energy order, keeping at most
    /// `max_conformers` and pruning candidates whose aligned RMS to an earlier
    /// retained candidate is strictly below `rmsd_threshold`. Zero disables
    /// pruning; energy ties keep input order. Symmetry uses the existing capped
    /// RDKit-style heavy-atom mapping. Coordinates and energies must be finite,
    /// and the caller is responsible for convergence and stereo validation.
    #[pyo3(signature = (conformers, energies, *, max_conformers, rmsd_threshold = 0.5, use_symmetry = true))]
    fn select_energy_ranked_diverse(
        &self,
        py: Python<'_>,
        conformers: Vec<Vec<[f64; 3]>>,
        energies: Vec<f64>,
        max_conformers: usize,
        rmsd_threshold: f64,
        use_symmetry: bool,
    ) -> PyResult<Vec<usize>> {
        let mol = self.inner.clone();
        py.detach(move || {
            chematic_3d::select_energy_ranked_diverse(
                &mol,
                &conformers,
                &energies,
                max_conformers,
                rmsd_threshold,
                use_symmetry,
            )
        })
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }
}
