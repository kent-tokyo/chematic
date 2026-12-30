//! Fast decoding of ASE `.traj` records for `chematic.ase_io`.
//!
//! Only the ordinary record is handled: little-endian float64 and int64 arrays
//! and plain JSON metadata. For anything else `record` returns `None`, and the
//! Python reader decodes that record and reports what is wrong with it.

use std::fs::File;
use std::io::{BufReader, Read, Seek};
use std::path::PathBuf;

use chematic_core::positional_file::PositionalFile;

use ndarray::{Array1, Array2, ArrayD, IxDyn};
use numpy::IntoPyArray;
use pyo3::exceptions::PyOSError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use serde_json::{Map, Value};

#[pyclass(name = "_TrajRecords", module = "chematic")]
pub struct TrajRecords {
    file: BufReader<PositionalFile>,
    size: u64,
    position: u64,
}

impl TrajRecords {
    /// The `length` bytes at `offset`, or `None` if they are not in the file.
    fn bytes(&mut self, offset: u64, length: u64) -> Option<Vec<u8>> {
        if offset.checked_add(length)? > self.size {
            return None;
        }
        // A relative seek keeps the buffer when the target is inside it.
        let step = i64::try_from(offset).ok()? - i64::try_from(self.position).ok()?;
        self.file.seek_relative(step).ok()?;
        let mut out = vec![0; usize::try_from(length).ok()?];
        if self.file.read_exact(&mut out).is_err() {
            self.position = self.file.stream_position().ok()?;
            return None;
        }
        self.position = offset + length;
        Some(out)
    }

    fn array<'py>(&mut self, py: Python<'py>, spec: &Value) -> Option<Bound<'py, PyAny>> {
        let [shape, dtype, offset] = spec.get("ndarray")?.as_array()?.as_slice() else {
            return None;
        };
        let shape: Vec<usize> = shape
            .as_array()?
            .iter()
            .map(|n| n.as_u64().and_then(|n| usize::try_from(n).ok()))
            .collect::<Option<_>>()?;
        let count = shape.iter().try_fold(1usize, |a, &n| a.checked_mul(n))?;
        let raw = self.bytes(offset.as_u64()?, (count as u64).checked_mul(8)?)?;
        let (words, _) = raw.as_chunks::<8>();
        match dtype.as_str()? {
            "float64" => {
                let values = words.iter().map(|w| f64::from_le_bytes(*w)).collect();
                let array = ArrayD::<f64>::from_shape_vec(IxDyn(&shape), values).ok()?;
                Some(array.into_pyarray(py).into_any())
            }
            "int64" => {
                let values = words.iter().map(|w| i64::from_le_bytes(*w)).collect();
                let array = ArrayD::<i64>::from_shape_vec(IxDyn(&shape), values).ok()?;
                Some(array.into_pyarray(py).into_any())
            }
            _ => None,
        }
    }

    fn per_atom_arrays<'py>(
        &mut self,
        py: Python<'py>,
        record: &Map<String, Value>,
    ) -> Option<Bound<'py, PyDict>> {
        let arrays = PyDict::new(py);
        for (stored, name) in [
            ("tags.", "tags"),
            ("momenta.", "momenta"),
            ("masses.", "masses"),
            ("magmoms.", "initial_magmoms"),
            ("charges.", "initial_charges"),
        ] {
            if let Some(spec) = record.get(stored) {
                arrays.set_item(name, self.array(py, spec)?).ok()?;
            } else if record.contains_key(stored.trim_end_matches('.')) {
                return None;
            }
        }
        Some(arrays)
    }

    /// Calculator results, without the calculator's name and parameters.
    fn results<'py>(
        &mut self,
        py: Python<'py>,
        record: &Map<String, Value>,
    ) -> Option<Bound<'py, PyDict>> {
        let results = PyDict::new(py);
        if let Some(calculator) = record.get("calculator.") {
            for (key, value) in calculator.as_object()? {
                if let Some(name) = key.strip_suffix('.') {
                    results.set_item(name, self.array(py, value)?).ok()?;
                } else if key != "name" && key != "parameters" {
                    results.set_item(key, plain(py, value)?).ok()?;
                }
            }
        } else if record.contains_key("calculator") {
            return None;
        }
        Some(results)
    }

    fn decode<'py>(&mut self, py: Python<'py>, offset: u64) -> Option<Bound<'py, PyTuple>> {
        let length = i64::from_le_bytes(self.bytes(offset, 8)?.try_into().ok()?);
        let text = self.bytes(offset.checked_add(8)?, u64::try_from(length).ok()?)?;
        let record: Map<String, Value> = serde_json::from_slice(&text).ok()?;
        if record.get("_little_endian").and_then(Value::as_bool) == Some(false) {
            return None;
        }
        let numbers = match record.get("numbers.") {
            Some(spec) => Some(self.array(py, spec)?),
            None if record.contains_key("numbers") => return None,
            None => None,
        };
        let positions = self.array(py, record.get("positions.")?)?;
        let arrays = self.per_atom_arrays(py, &record)?;
        let results = self.results(py, &record)?;
        let constraints = match record.get("constraints") {
            None => None,
            Some(value) => Some(value.as_str()?),
        };
        let optional = |key: &str| match record.get(key) {
            None => Some(py.None().into_bound(py)),
            Some(value) => plain(py, value),
        };
        let items = [
            numbers.unwrap_or_else(|| py.None().into_bound(py)),
            positions,
            match record.get("cell") {
                None => py.None().into_bound(py),
                Some(value) => cell(py, value)?,
            },
            match record.get("pbc") {
                None => py.None().into_bound(py),
                Some(value) => pbc(py, value)?,
            },
            arrays.into_any(),
            optional("info")?,
            results.into_any(),
            constraints.into_pyobject(py).ok()?.into_any(),
        ];
        PyTuple::new(py, items).ok()
    }
}

/// A 3x3 `cell` as an array.
fn cell<'py>(py: Python<'py>, value: &Value) -> Option<Bound<'py, PyAny>> {
    let mut values = Vec::with_capacity(9);
    let rows = value.as_array().filter(|rows| rows.len() == 3)?;
    for row in rows {
        for x in row.as_array().filter(|row| row.len() == 3)? {
            values.push(x.as_f64()?);
        }
    }
    let array = Array2::from_shape_vec((3, 3), values).ok()?;
    Some(array.into_pyarray(py).into_any())
}

/// Three periodicity flags as an array.
fn pbc<'py>(py: Python<'py>, value: &Value) -> Option<Bound<'py, PyAny>> {
    let flags = value
        .as_array()
        .filter(|flags| flags.len() == 3)?
        .iter()
        .map(Value::as_bool)
        .collect::<Option<Vec<_>>>()?;
    Some(Array1::from_vec(flags).into_pyarray(py).into_any())
}

/// JSON metadata without stored arrays, as `json.loads` would give it.
fn plain<'py>(py: Python<'py>, value: &Value) -> Option<Bound<'py, PyAny>> {
    Some(match value {
        Value::Null => py.None().into_bound(py),
        Value::Bool(b) => b.into_pyobject(py).ok()?.to_owned().into_any(),
        Value::Number(n) => match (n.as_i64(), n.is_f64()) {
            (Some(i), _) => i.into_pyobject(py).ok()?.into_any(),
            (None, true) => n.as_f64()?.into_pyobject(py).ok()?.into_any(),
            (None, false) => return None,
        },
        Value::String(s) => s.into_pyobject(py).ok()?.into_any(),
        Value::Array(items) => {
            let items = items
                .iter()
                .map(|v| plain(py, v))
                .collect::<Option<Vec<_>>>()?;
            PyList::new(py, items).ok()?.into_any()
        }
        Value::Object(map) => {
            let out = PyDict::new(py);
            for (key, item) in map {
                if key == "__ndarray__" || key.ends_with('.') {
                    return None;
                }
                out.set_item(key, plain(py, item)?).ok()?;
            }
            out.into_any()
        }
    })
}

#[pymethods]
impl TrajRecords {
    #[new]
    fn new(path: PathBuf) -> PyResult<Self> {
        let error = |e: std::io::Error| PyOSError::new_err(format!("{}: {e}", path.display()));
        let file = File::open(&path).map_err(error)?;
        let size = file.metadata().map_err(error)?.len();
        Ok(Self {
            file: BufReader::with_capacity(1 << 16, PositionalFile::new(file)),
            size,
            position: 0,
        })
    }

    /// `(numbers, positions, cell, pbc, arrays, info, results, constraints)`
    /// of the record at `offset`, or `None`.
    fn record<'py>(&mut self, py: Python<'py>, offset: u64) -> Option<Bound<'py, PyTuple>> {
        self.decode(py, offset)
    }
}
