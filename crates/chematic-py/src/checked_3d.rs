//! 3D functions that report failures instead of returning stand-in
//! coordinates.

use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::Mol;
use crate::formats::{extract_coordinate_rows, flat_to_coords3d};

fn rows(coords: &chematic_3d::Coords3D) -> Vec<Vec<f64>> {
    coords.points.iter().map(|p| vec![p.x, p.y, p.z]).collect()
}

/// Checked 3D coordinates from SMILES: hydrogens added, ETKDG, MMFF94, then
/// bond-length, overlap and stereo checks.
///
/// Returns a dict. On success ``ok`` is True with ``mol`` (all hydrogens
/// explicit), ``coords``, ``parsed_atom_count`` and ``mmff_energy``. On
/// failure ``ok`` is False with ``reason`` (``"parse_error"``,
/// ``"disconnected"``, ``"mmff_unavailable"``, ``"embed_failed"``,
/// ``"invalid_molecule"`` or ``"no_acceptable_conformer"``) and ``message``.
#[pyfunction]
#[pyo3(signature = (smiles, *, num_confs = 5, max_iterations = 2000, random_seed = 42))]
fn embed_smiles_checked<'py>(
    py: Python<'py>,
    smiles: &str,
    num_confs: usize,
    max_iterations: u32,
    random_seed: i32,
) -> PyResult<Bound<'py, PyDict>> {
    let mut options = chematic_3d::EmbedSmilesOptions::default();
    options.num_confs = num_confs;
    options.max_iterations = max_iterations;
    options.random_seed = random_seed;
    let smiles = smiles.to_owned();
    let outcome = py.detach(move || {
        let mut rejections = chematic_3d::ConformerRejections::default();
        chematic_3d::embed_smiles_checked_with_rejections(&smiles, &options, &mut rejections)
            .map_err(|error| (error.code(), error.message_with(&rejections)))
    });
    let result = PyDict::new(py);
    match outcome {
        Ok(conformer) => {
            result.set_item("ok", true)?;
            result.set_item("coords", rows(&conformer.coords))?;
            result.set_item("parsed_atom_count", conformer.parsed_atom_count)?;
            result.set_item("mmff_energy", conformer.mmff_energy)?;
            result.set_item("mol", Mol::bare(conformer.molecule))?;
        }
        Err((reason, message)) => {
            result.set_item("ok", false)?;
            result.set_item("reason", reason)?;
            result.set_item("message", message)?;
        }
    }
    Ok(result)
}

#[pymethods]
impl Mol {
    /// MMFF94 optimization that says whether it worked.
    ///
    /// Returns a dict with ``status`` (``"converged"``, ``"not_converged"``,
    /// ``"line_search_failed"``, ``"mmff_unavailable"`` or
    /// ``"invalid_coordinates"``), ``coords`` (the input ones when nothing was
    /// optimized), ``energy`` (kcal/mol or None), ``detail`` and
    /// ``implicit_hydrogens`` (True when hydrogens that are not atoms took no
    /// part: call ``add_hydrogens()`` first).
    #[pyo3(signature = (coords, *, max_iterations = 200))]
    fn minimize_mmff94_report<'py>(
        &self,
        py: Python<'py>,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
        max_iterations: u32,
    ) -> PyResult<Bound<'py, PyDict>> {
        let mol = self.inner.clone();
        let report = py.detach(move || {
            let coords = flat_to_coords3d(&coords);
            chematic_3d::minimize_mmff94_report(&mol, &coords, max_iterations)
        });
        let result = PyDict::new(py);
        result.set_item("status", report.status.as_str())?;
        result.set_item("coords", rows(&report.coords))?;
        result.set_item("energy", report.energy)?;
        result.set_item("detail", report.detail)?;
        result.set_item("implicit_hydrogens", report.implicit_hydrogens)?;
        Ok(result)
    }

    /// `generate_3d_etkdg` with the method used.
    ///
    /// Returns a dict with ``coords``, ``method`` (``"etkdg"``, or
    /// ``"dreiding"`` when embedding failed) and ``etkdg_error``.
    fn generate_3d_etkdg_report<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let mol = self.inner.clone();
        let embedded = py.detach(move || chematic_3d::embed_or_dreiding(&mol));
        let result = PyDict::new(py);
        result.set_item("coords", rows(&embedded.coords))?;
        let method = if embedded.etkdg_error.is_none() {
            "etkdg"
        } else {
            "dreiding"
        };
        result.set_item("method", method)?;
        result.set_item("etkdg_error", embedded.etkdg_error)?;
        Ok(result)
    }
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(pyo3::wrap_pyfunction!(embed_smiles_checked, m)?)
}
