//! Python XTC / TRR / DCD reading from a file path without loading the
//! whole file (`chematic_trajectory::stream`): random access by frame number
//! and sequential iteration, one frame in memory at a time.
use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use chematic_core::positional_file::PositionalFile;
use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::TrajectoryFormat;
use chematic_trajectory::dcd::{DcdCellConvention, DcdFourDimensionalReader};
use chematic_trajectory::stream::{FrameReader, IndexedTrajectory, StreamLimits};
use ndarray::Array2;
use numpy::IntoPyArray;
use pyo3::exceptions::{PyIndexError, PyOSError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyInt, PySlice};

fn points<'py>(py: Python<'py>, rows: Vec<[f64; 3]>) -> Bound<'py, PyAny> {
    let n = rows.len();
    let flat: Vec<f64> = rows.into_iter().flatten().collect();
    Array2::from_shape_vec((n, 3), flat)
        .expect("rows of three")
        .into_pyarray(py)
        .into_any()
}

/// A frame as a dict of numpy arrays: ``positions`` (n, 3) and ``cell``
/// (3, 3) in Å, ``velocities`` (Å/ps) and ``forces`` (kJ/(mol Å)) or None,
/// ``time_ps`` and ``step`` or None.
fn frame_dict<'py>(py: Python<'py>, frame: Frame) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("positions", points(py, frame.positions))?;
    d.set_item("velocities", frame.velocities.map(|v| points(py, v)))?;
    d.set_item("forces", frame.forces.map(|v| points(py, v)))?;
    d.set_item("cell", frame.cell.map(|c| points(py, c.to_vec())))?;
    d.set_item("time_ps", frame.time_ps)?;
    d.set_item("step", frame.step)?;
    Ok(d)
}

fn parse_format(format: Option<&str>, path: &Path) -> PyResult<TrajectoryFormat> {
    let name = match format {
        Some(f) => f.to_string(),
        None => path
            .extension()
            .and_then(|e| e.to_str())
            .unwrap_or_default()
            .to_string(),
    };
    TrajectoryFormat::parse(&name).ok_or_else(|| {
        PyValueError::new_err(
            "format must be 'xtc', 'trr' or 'dcd' (or a path with that extension)",
        )
    })
}

fn parse_angles(name: &str) -> PyResult<DcdCellConvention> {
    DcdCellConvention::parse(name).ok_or_else(|| {
        PyValueError::new_err(
            "dcd_cell_angles must be 'cosines', 'degrees', 'charmm-matrix', 'auto' or 'unambiguous'",
        )
    })
}

fn open(path: &Path) -> PyResult<BufReader<File>> {
    File::open(path)
        .map(|f| BufReader::with_capacity(1 << 20, f))
        .map_err(|e| PyOSError::new_err(format!("{}: {e}", path.display())))
}

/// Read an XTC, TRR or DCD file of any size from ``path``.
///
/// ``len(reader)`` and ``reader[i]`` / ``reader[a:b:c]`` index the file
/// once (XTC: frame headers only; TRR/DCD: every frame validated), then seek
/// to one frame at a time. ``for frame in reader`` reads frames in order
/// without an index. Each frame is a dict of numpy arrays (see
/// :func:`read_trajectory` for keys and units). ``format`` defaults to the
/// file extension. ``dcd_cell_angles``: ``"cosines"`` (default),
/// ``"degrees"``, ``"charmm-matrix"`` (CHARMM c36 symmetric box),
/// ``"unambiguous"`` (reject conflicting valid interpretations), or
/// ``"auto"`` (the VMD / MDAnalysis per-frame guess). The file must not
/// change while the reader is in use.
#[pyclass(name = "TrajectoryReader", unsendable)]
pub struct PyTrajectoryReader {
    path: PathBuf,
    format: TrajectoryFormat,
    angles: DcdCellConvention,
    index: Option<IndexedTrajectory<BufReader<PositionalFile>>>,
}

impl PyTrajectoryReader {
    fn index(
        &mut self,
        py: Python<'_>,
    ) -> PyResult<&mut IndexedTrajectory<BufReader<PositionalFile>>> {
        if self.index.is_none() {
            // Forked processes share a file's position, so the indexed reader
            // keeps its own.
            let input = open(&self.path)?.into_inner();
            let input = BufReader::with_capacity(1 << 20, PositionalFile::new(input));
            let (format, angles) = (self.format, self.angles);
            let built = py
                .detach(|| IndexedTrajectory::open(input, format, StreamLimits::default(), angles));
            self.index = Some(built.map_err(PyValueError::new_err)?);
        }
        Ok(self.index.as_mut().expect("index built above"))
    }
}

#[pymethods]
impl PyTrajectoryReader {
    #[new]
    #[pyo3(signature = (path, format = None, *, dcd_cell_angles = "cosines"))]
    fn new(path: PathBuf, format: Option<&str>, dcd_cell_angles: &str) -> PyResult<Self> {
        let format = parse_format(format, &path)?;
        let angles = parse_angles(dcd_cell_angles)?;
        open(&path)?;
        Ok(Self {
            path,
            format,
            angles,
            index: None,
        })
    }

    fn __len__(&mut self, py: Python<'_>) -> PyResult<usize> {
        Ok(self.index(py)?.len())
    }

    fn __getitem__<'py>(
        &mut self,
        py: Python<'py>,
        key: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let index = self.index(py)?;
        let len = index.len();
        if let Ok(slice) = key.cast::<PySlice>() {
            let s = slice.indices(len as isize)?;
            let mut out = Vec::with_capacity(s.slicelength);
            let mut i = s.start;
            for _ in 0..s.slicelength {
                let frame = py.detach(|| index.read(i as usize));
                out.push(frame_dict(py, frame.map_err(PyValueError::new_err)?)?);
                i += s.step;
            }
            return Ok(out.into_pyobject(py)?.into_any());
        }
        if !key.is_instance_of::<PyInt>() {
            return Err(PyTypeError::new_err("index must be an int or a slice"));
        }
        let i: isize = key.extract()?;
        let i = if i < 0 { i + len as isize } else { i };
        if i < 0 || i as usize >= len {
            return Err(PyIndexError::new_err("frame index out of range"));
        }
        let frame = py
            .detach(|| index.read(i as usize))
            .map_err(PyValueError::new_err)?;
        Ok(frame_dict(py, frame)?.into_any())
    }

    fn __iter__(&self) -> PyResult<PyTrajectoryFrames> {
        let reader = FrameReader::new(
            open(&self.path)?,
            self.format,
            StreamLimits::default(),
            self.angles,
        )
        .map_err(PyValueError::new_err)?;
        Ok(PyTrajectoryFrames { reader })
    }

    /// Format name: ``"xtc"``, ``"trr"`` or ``"dcd"``.
    #[getter]
    fn format(&self) -> &'static str {
        match self.format {
            TrajectoryFormat::Xtc => "xtc",
            TrajectoryFormat::Trr => "trr",
            TrajectoryFormat::Dcd => "dcd",
        }
    }

    /// Release the index and its open file; it is rebuilt on the next use.
    fn close(&mut self) {
        self.index = None;
    }

    fn __enter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __exit__(
        &mut self,
        _ty: &Bound<'_, PyAny>,
        _value: &Bound<'_, PyAny>,
        _tb: &Bound<'_, PyAny>,
    ) -> bool {
        self.close();
        false
    }
}

/// Frames of a :class:`TrajectoryReader` in file order.
#[pyclass(name = "TrajectoryFrames", unsendable)]
pub struct PyTrajectoryFrames {
    reader: FrameReader<BufReader<File>>,
}

#[pymethods]
impl PyTrajectoryFrames {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let reader = &mut self.reader;
        match py.detach(|| reader.next()) {
            None => Ok(None),
            Some(frame) => Ok(Some(frame_dict(py, frame.map_err(PyValueError::new_err)?)?)),
        }
    }
}

/// Sequential DCD reader that retains the source's fourth coordinate.
///
/// Each frame contains ``positions`` and ``cell`` in Å and ``fourth`` as a
/// one-dimensional array. The fourth component's meaning and units are set
/// by the source program. Files combining fixed atoms and fourth coordinates
/// are not supported.
#[pyclass(name = "DcdFourDimensionalReader", unsendable)]
pub struct PyDcdFourDimensionalReader {
    reader: Option<DcdFourDimensionalReader<BufReader<File>>>,
    angles: DcdCellConvention,
}

#[pymethods]
impl PyDcdFourDimensionalReader {
    #[new]
    #[pyo3(signature = (path, *, dcd_cell_angles = "cosines"))]
    fn new(path: PathBuf, dcd_cell_angles: &str) -> PyResult<Self> {
        let angles = parse_angles(dcd_cell_angles)?;
        let limits = StreamLimits::default();
        let reader = DcdFourDimensionalReader::new(
            open(&path)?,
            u64::MAX,
            limits.max_atoms,
            limits.max_frames,
        )
        .map_err(|e| PyValueError::new_err(format!("DCD: {e:?}")))?;
        Ok(Self {
            reader: Some(reader),
            angles,
        })
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__<'py>(&mut self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        let Some(reader) = &mut self.reader else {
            return Ok(None);
        };
        let Some(frame) = py.detach(|| reader.next()) else {
            self.reader = None;
            return Ok(None);
        };
        let frame = frame.map_err(|e| PyValueError::new_err(format!("DCD: {e:?}")))?;
        let cell = frame
            .spatial
            .cell_matrix_with(self.angles)
            .map_err(|e| PyValueError::new_err(format!("DCD: {e:?}")))?;
        let result = PyDict::new(py);
        result.set_item("positions", points(py, frame.spatial.positions))?;
        result.set_item("cell", cell.map(|c| points(py, c.to_vec())))?;
        result.set_item("fourth", frame.fourth.into_pyarray(py))?;
        Ok(Some(result))
    }

    /// Close the file; subsequent iteration ends immediately.
    fn close(&mut self) {
        self.reader = None;
    }

    fn __enter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    fn __exit__(
        &mut self,
        _ty: &Bound<'_, PyAny>,
        _value: &Bound<'_, PyAny>,
        _tb: &Bound<'_, PyAny>,
    ) -> bool {
        self.close();
        false
    }
}

pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyTrajectoryReader>()?;
    module.add_class::<PyTrajectoryFrames>()?;
    module.add_class::<PyDcdFourDimensionalReader>()?;
    Ok(())
}
