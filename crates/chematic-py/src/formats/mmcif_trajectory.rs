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
    #[getter]
    fn frame_indices(&self) -> Vec<usize> {
        self.inner.frame_indices().to_vec()
    }
    #[getter]
    fn source_rows(&self) -> Vec<usize> {
        self.inner.source_rows().to_vec()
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
