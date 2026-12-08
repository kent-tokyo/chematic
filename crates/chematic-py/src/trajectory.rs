//! Python access to the streaming trajectory analysis foundation.
use pyo3::{exceptions::PyValueError, prelude::*};

fn input_error(error: chematic_trajectory::Error) -> PyErr {
    PyValueError::new_err(format!("trajectory analysis: {error:?}"))
}

/// Online per-atom population RMSF. Align and unwrap frames before pushing.
#[pyclass(name = "TrajectoryRmsf")]
pub struct TrajectoryRmsf {
    inner: chematic_trajectory::RmsfAccumulator,
}
#[pymethods]
impl TrajectoryRmsf {
    /// Create an accumulator for 1..=1,000,000 atoms.
    #[new]
    fn new(atom_count: usize) -> PyResult<Self> {
        if !(1..=1_000_000).contains(&atom_count) {
            return Err(PyValueError::new_err(
                "atom_count must be between 1 and 1000000",
            ));
        }
        Ok(Self {
            inner: chematic_trajectory::RmsfAccumulator::new(atom_count),
        })
    }
    /// Add one frame of [x, y, z] coordinates. Failed updates are atomic.
    fn push(&mut self, positions: Vec<[f64; 3]>) -> PyResult<()> {
        self.inner.push(&positions).map_err(input_error)
    }
    #[getter]
    fn frame_count(&self) -> u64 {
        self.inner.frame_count()
    }
    /// Population RMSF, in the input coordinate units.
    fn rmsf(&self) -> PyResult<Vec<f64>> {
        self.inner.rmsf().map_err(input_error)
    }
}

/// RMSD after proper-rotation alignment using the same selected atom indices
/// for fitting and scoring. Coordinate units are supplied by the caller.
#[pyfunction]
fn trajectory_aligned_rmsd(
    reference: Vec<[f64; 3]>,
    mobile: Vec<[f64; 3]>,
    selection: Vec<usize>,
) -> PyResult<f64> {
    chematic_trajectory::aligned_rmsd(&reference, &mobile, &selection)
        .map(|result| result.rmsd)
        .map_err(input_error)
}

pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    crate::lammps::register(module)?;
    module.add_class::<TrajectoryRmsf>()?;
    module.add_function(wrap_pyfunction!(trajectory_aligned_rmsd, module)?)?;
    Ok(())
}
