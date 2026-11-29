//! RDKit ``pruneRmsThresh`` selection on caller-supplied conformers.

use crate::Mol;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

#[pymethods]
impl Mol {
    /// Indices of the conformers RDKit's ``pruneRmsThresh`` keeps, in order.
    ///
    /// Each conformer is compared with the earlier kept ones by aligned
    /// heavy-atom RMS (minimized over heavy-atom automorphisms when
    /// ``use_symmetry=True``, RDKit's ETKDGv3 default) and kept only when every
    /// RMS is at least ``threshold``. Use it on any ensemble, for example
    /// before or after MMFF optimization.
    #[pyo3(signature = (conformers, threshold, *, use_symmetry = true))]
    fn rdkit_prune_conformers_by_rms(
        &self,
        py: Python<'_>,
        conformers: Vec<Vec<[f64; 3]>>,
        threshold: f64,
        use_symmetry: bool,
    ) -> PyResult<Vec<usize>> {
        let n = self.inner.atom_count();
        if let Some(bad) = conformers.iter().position(|c| c.len() != n) {
            return Err(PyValueError::new_err(format!(
                "conformer {bad} has {} coordinates; expected {n}",
                conformers[bad].len()
            )));
        }
        if conformers
            .iter()
            .flatten()
            .flatten()
            .any(|v| !v.is_finite())
        {
            return Err(PyValueError::new_err("coordinates must be finite"));
        }
        if threshold.is_nan() {
            return Err(PyValueError::new_err("threshold must not be NaN"));
        }
        let mol = self.inner.clone();
        Ok(py.detach(move || {
            chematic_3d::rdkit_prune_conformers_by_rms(&mol, &conformers, threshold, use_symmetry)
        }))
    }
}
