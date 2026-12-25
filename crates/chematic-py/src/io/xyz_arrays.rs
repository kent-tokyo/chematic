//! Extended XYZ frames as numpy arrays (`chematic.ase_io` reads through this).
use std::collections::VecDeque;
use std::fs::File;
use std::io::BufReader;
use std::path::PathBuf;

use chematic_mol::{
    ExtxyzBlockReader, XyzArrayFrame, XyzColumnValues, XyzError, parse_extxyz_arrays,
};
use ndarray::{Array, Array1, Array2, ArrayD, IxDyn};
use numpy::IntoPyArray;
use pyo3::exceptions::{PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use rayon::prelude::*;

/// Frames and bytes read ahead for one parallel parsing step.
const BATCH_FRAMES: usize = 64;
const BATCH_BYTES: usize = 8 << 20;

fn column<'py, T: numpy::Element>(
    py: Python<'py>,
    values: Vec<T>,
    rows: usize,
    count: usize,
) -> PyResult<Bound<'py, PyAny>> {
    let shape: &[usize] = if count == 1 { &[rows] } else { &[rows, count] };
    let array: ArrayD<T> = Array::from_shape_vec(IxDyn(shape), values)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(array.into_pyarray(py).into_any())
}

fn frame_dict<'py>(py: Python<'py>, frame: XyzArrayFrame) -> PyResult<Bound<'py, PyDict>> {
    let n = frame.elements.len();
    let d = PyDict::new(py);
    let numbers: Array1<i64> = frame
        .elements
        .iter()
        .map(|e| i64::from(e.atomic_number()))
        .collect();
    d.set_item("numbers", numbers.into_pyarray(py))?;
    d.set_item("positions", column(py, frame.positions, n, 3)?)?;
    match frame.lattice {
        Some(l) => {
            let cell = Array2::from_shape_vec((3, 3), l.to_vec())
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
            d.set_item("cell", cell.into_pyarray(py))?;
        }
        None => d.set_item("cell", py.None())?,
    }
    let arrays = PyDict::new(py);
    for c in frame.columns {
        if arrays.contains(&c.name)? {
            return Err(PyValueError::new_err(format!(
                "duplicate property name {:?}",
                c.name
            )));
        }
        let value = match c.values {
            XyzColumnValues::Real(v) => column(py, v, n, c.count)?,
            XyzColumnValues::Integer(v) => column(py, v, n, c.count)?,
            XyzColumnValues::Logical(v) => column(py, v, n, c.count)?,
            // numpy string arrays are built on the Python side.
            XyzColumnValues::Str(v) if c.count == 1 => PyList::new(py, v)?.into_any(),
            XyzColumnValues::Str(v) => {
                let rows = v
                    .chunks(c.count)
                    .map(|row| PyList::new(py, row))
                    .collect::<PyResult<Vec<_>>>()?;
                PyList::new(py, rows)?.into_any()
            }
        };
        arrays.set_item(&c.name, value)?;
    }
    d.set_item("arrays", arrays)?;
    let info = PyDict::new(py);
    for (k, v) in frame.info {
        info.set_item(k, v)?;
    }
    d.set_item("info", info)?;
    d.set_item("comment", frame.comment)?;
    Ok(d)
}

/// Iterator over the frames of one Extended XYZ file. Frames are parsed a
/// batch at a time on several threads and returned in file order.
#[pyclass(name = "_ExtxyzArrayIter", module = "chematic")]
pub struct ExtxyzArrayIter {
    /// `None` once a frame has failed.
    blocks: Option<ExtxyzBlockReader<BufReader<File>>>,
    ready: VecDeque<Result<XyzArrayFrame, XyzError>>,
}

impl ExtxyzArrayIter {
    fn fill(&mut self) {
        let mut batch = Vec::with_capacity(BATCH_FRAMES);
        let mut bytes = 0;
        while batch.len() < BATCH_FRAMES && bytes < BATCH_BYTES {
            let Some(block) = self.blocks.as_mut().and_then(Iterator::next) else {
                break;
            };
            bytes += block.as_ref().map_or(0, String::len);
            batch.push(block);
        }
        self.ready = batch
            .into_par_iter()
            .map(|block| block.and_then(|text| parse_extxyz_arrays(&text)))
            .collect::<Vec<_>>()
            .into();
    }
}

#[pymethods]
impl ExtxyzArrayIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        if self.ready.is_empty() {
            py.detach(|| self.fill());
        }
        match self.ready.pop_front() {
            None => Ok(None),
            Some(Err(e)) => {
                // Nothing after the first bad frame is returned.
                self.ready.clear();
                self.blocks = None;
                Err(PyValueError::new_err(e.to_string()))
            }
            Some(Ok(frame)) => frame_dict(py, frame).map(Some),
        }
    }
}

#[pyfunction]
pub fn _iter_extxyz_arrays(path: PathBuf) -> PyResult<ExtxyzArrayIter> {
    let file =
        File::open(&path).map_err(|e| PyOSError::new_err(format!("{}: {e}", path.display())))?;
    Ok(ExtxyzArrayIter {
        blocks: Some(ExtxyzBlockReader::new(BufReader::with_capacity(
            1 << 20,
            file,
        ))),
        ready: VecDeque::new(),
    })
}
