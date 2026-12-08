//! Streaming radial distribution and coordination numbers for Python.
use chematic_trajectory::{
    Frame,
    rdf::{RdfAccumulator, RdfError},
};
use pyo3::{exceptions::PyValueError, prelude::*, types::PyDict};

fn error(value: RdfError) -> PyErr {
    PyValueError::new_err(format!("trajectory RDF: {value:?}"))
}

/// RDF for fully periodic homogeneous three-dimensional systems.
/// Coordinates, cell rows, and cutoff use Å. Bins are [lower, upper);
/// self-pairs are excluded, including for overlapping selections. The caller
/// must maintain atom correspondence and choose an appropriate homogeneous
/// system. The cutoff must not exceed half the smallest cell height.
#[pyclass(name = "TrajectoryRdf")]
pub struct TrajectoryRdf {
    inner: RdfAccumulator,
}
#[pymethods]
impl TrajectoryRdf {
    /// `max_pairs_per_frame` bounds ordered non-self reference/target pairs.
    #[new]
    #[pyo3(signature = (atom_count, references, targets, cutoff, bins, *, max_pairs_per_frame=100_000))]
    fn new(
        atom_count: usize,
        references: Vec<usize>,
        targets: Vec<usize>,
        cutoff: f64,
        bins: usize,
        max_pairs_per_frame: usize,
    ) -> PyResult<Self> {
        if atom_count == 0 || atom_count > 1_000_000 {
            return Err(PyValueError::new_err(
                "atom_count must be between 1 and 1000000",
            ));
        }
        Ok(Self {
            inner: RdfAccumulator::new(
                atom_count,
                &references,
                &targets,
                cutoff,
                bins,
                max_pairs_per_frame,
            )
            .map_err(error)?,
        })
    }
    /// Add one frame; invalid updates leave accumulated data unchanged.
    fn push(&mut self, positions: Vec<[f64; 3]>, cell: [[f64; 3]; 3]) -> PyResult<()> {
        let frame = Frame {
            positions,
            velocities: None,
            forces: None,
            cell: Some(cell),
            time_ps: None,
            step: None,
        };
        self.inner.push(&frame).map_err(error)
    }
    /// Return bin edges, raw counts, normalized RDF, cumulative coordination,
    /// and accepted frame count. Raises ValueError before the first frame.
    fn result<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let result = self.inner.result().map_err(error)?;
        let output = PyDict::new(py);
        output.set_item("bin_edges", result.bin_edges)?;
        output.set_item("counts", result.counts)?;
        output.set_item("rdf", result.rdf)?;
        output.set_item("coordination", result.coordination)?;
        output.set_item("frame_count", result.frame_count)?;
        Ok(output)
    }
}
pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<TrajectoryRdf>()?;
    Ok(())
}
