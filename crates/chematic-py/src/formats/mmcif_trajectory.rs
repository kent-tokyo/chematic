//! Explicit mmCIF source-row mapping for trajectory frames.
use super::mmcif_selection::{PyMmcifSelection, PyMmcifStructure};
use chematic_trajectory::topology::MappedSelection;
use pyo3::{exceptions::PyValueError, prelude::*, types::PyDict};

/// A validated source-row to trajectory-index selection. The caller is
/// responsible for ensuring the supplied mapping matches the trajectory.
#[pyclass(name = "TrajectorySelection", frozen)]
struct PyTrajectorySelection {
    inner: MappedSelection,
}

#[pymethods]
impl PyMmcifStructure {
    /// Map this structure's selection to frame indices using a list where
    /// entry i is the mmCIF source row corresponding to frame atom i.
    #[cfg(feature = "trajectory")]
    fn map_trajectory_selection(
        &self,
        selection: &PyMmcifSelection,
        frame_to_row: Vec<usize>,
    ) -> PyResult<PyTrajectorySelection> {
        let selection = self.own(selection)?;
        let inner = MappedSelection::new(self.inner.structure(), &frame_to_row, selection)
            .map_err(|e| PyValueError::new_err(format!("trajectory mapping: {e:?}")))?;
        Ok(PyTrajectorySelection { inner })
    }
}

#[pymethods]
impl PyTrajectorySelection {
    /// Map selected PDB ATOM/HETATM source rows to trajectory indices.
    /// The caller must verify that frame_to_row matches the trajectory order.
    #[staticmethod]
    #[pyo3(signature = (text, selected_rows, frame_to_row, *, allow_metadata_loss = false))]
    fn from_pdb(
        text: &str,
        selected_rows: Vec<usize>,
        frame_to_row: Vec<usize>,
        allow_metadata_loss: bool,
    ) -> PyResult<Self> {
        let report =
            chematic_mol::select_pdb_atoms(text, Some(&selected_rows), allow_metadata_loss)
                .map_err(|e| PyValueError::new_err(format!("PDB selection: {e}")))?;
        let inner = MappedSelection::from_pdb(&report, &frame_to_row)
            .map_err(|e| PyValueError::new_err(format!("trajectory mapping: {e:?}")))?;
        Ok(Self { inner })
    }

    #[getter]
    fn frame_indices(&self) -> Vec<usize> {
        self.inner.frame_indices().to_vec()
    }
    #[getter]
    fn source_rows(&self) -> Vec<usize> {
        self.inner.source_rows().to_vec()
    }
    /// Fit and score the selected atoms between two full frames. Coordinates
    /// must use the same atom mapping and be unwrapped before alignment.
    fn aligned_rmsd(
        &self,
        reference: &Bound<'_, PyDict>,
        mobile: &Bound<'_, PyDict>,
    ) -> PyResult<f64> {
        let reference = crate::trajectory_io::dict_frame(reference)?;
        let mobile = crate::trajectory_io::dict_frame(mobile)?;
        self.inner
            .aligned_rmsd(&reference, &mobile)
            .map(|result| result.rmsd)
            .map_err(|e| PyValueError::new_err(format!("trajectory alignment: {e:?}")))
    }

    /// Project coordinates, velocities and forces in frame order, retaining
    /// cell, time and step. Does not perform periodic unwrapping.
    fn project<'py>(
        &self,
        py: Python<'py>,
        frame: &Bound<'py, PyDict>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let frame = crate::trajectory_io::dict_frame(frame)?;
        let out = self
            .inner
            .project(&frame)
            .map_err(|e| PyValueError::new_err(format!("trajectory projection: {e:?}")))?;
        crate::trajectory_io::frame_dict(py, out)
    }
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyTrajectorySelection>()
}
