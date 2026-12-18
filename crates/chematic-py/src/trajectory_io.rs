//! Python whole-file XTC / TRR / DCD reading and writing
//! (`chematic_trajectory::bytes_io`).
use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings, metadata_losses,
    read_frames_with_convention, read_frames_with_source_losses, write_frames,
    write_frames_lossless_metadata,
};
use chematic_trajectory::dcd::{CellAngles, DcdCellConvention};

use chematic_trajectory::selection::AtomSelection;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};

fn format(name: &str) -> PyResult<TrajectoryFormat> {
    TrajectoryFormat::parse(name)
        .ok_or_else(|| PyValueError::new_err("format must be 'xtc', 'trr' or 'dcd'"))
}

pub(crate) fn frame_dict<'py>(py: Python<'py>, frame: Frame) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("positions", frame.positions)?;
    d.set_item("velocities", frame.velocities)?;
    d.set_item("forces", frame.forces)?;
    d.set_item("cell", frame.cell)?;
    d.set_item("time_ps", frame.time_ps)?;
    d.set_item("step", frame.step)?;
    Ok(d)
}

pub(crate) fn dict_frame(d: &Bound<'_, PyDict>) -> PyResult<Frame> {
    fn get<'py, T: FromPyObjectOwned<'py>>(
        d: &Bound<'py, PyDict>,
        key: &str,
    ) -> PyResult<Option<T>> {
        match d.get_item(key)? {
            Some(v) if !v.is_none() => Ok(Some(v.extract().map_err(Into::into)?)),
            _ => Ok(None),
        }
    }
    Ok(Frame {
        positions: get(d, "positions")?
            .ok_or_else(|| PyValueError::new_err("frame needs 'positions'"))?,
        velocities: get(d, "velocities")?,
        forces: get(d, "forces")?,
        cell: get(d, "cell")?,
        time_ps: get(d, "time_ps")?,
        step: get(d, "step")?,
    })
}

/// Ordered atom indices for projecting frames with the same atom order.
#[pyclass(name = "TrajectoryAtomSelection", frozen)]
struct PyTrajectoryAtomSelection {
    inner: AtomSelection,
}

#[pymethods]
impl PyTrajectoryAtomSelection {
    #[new]
    fn new(atom_count: usize, indices: Vec<usize>) -> PyResult<Self> {
        let inner = AtomSelection::new(atom_count, indices)
            .map_err(|e| PyValueError::new_err(format!("trajectory selection: {e:?}")))?;
        Ok(Self { inner })
    }

    #[getter]
    fn indices(&self) -> Vec<usize> {
        self.inner.indices().to_vec()
    }

    fn project<'py>(
        &self,
        py: Python<'py>,
        frame: &Bound<'py, PyDict>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let frame = dict_frame(frame)?;
        let projected = self
            .inner
            .project(&frame)
            .map_err(|e| PyValueError::new_err(format!("trajectory projection: {e:?}")))?;
        frame_dict(py, projected)
    }
}

/// Read every frame of an XTC, TRR or DCD file given as bytes.
///
/// Returns a list of dicts with ``positions`` and ``cell`` (Å), ``velocities``
/// (Å/ps), ``forces`` (kJ/(mol Å)), ``time_ps`` and ``step``; absent data is
/// None. XTC has no velocities or forces, DCD stores no step or time per
/// frame. ``dcd_cell_angles`` says how DCD cell angles are stored:
/// ``"cosines"`` (CHARMM/NAMD and chematic) or ``"degrees"``. Set
/// ``format="auto"`` to detect XTC, TRR or DCD from the header. Cell
/// conventions also accept ``"charmm-matrix"`` or heuristic ``"auto"``;
/// the latter may misclassify ambiguous positive shape matrices. Use
/// ``"unambiguous"`` to reject conflicting valid cell interpretations.
#[pyfunction]
#[pyo3(signature = (data, format, *, dcd_cell_angles = "cosines"))]
fn read_trajectory<'py>(
    py: Python<'py>,
    data: &[u8],
    format: &str,
    dcd_cell_angles: &str,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let angles = DcdCellConvention::parse(dcd_cell_angles).ok_or_else(|| {
        PyValueError::new_err(
            "dcd_cell_angles must be 'cosines', 'degrees', 'charmm-matrix', 'auto' or 'unambiguous'",
        )
    })?;
    let fmt = if format.eq_ignore_ascii_case("auto") {
        TrajectoryFormat::detect(data)
            .ok_or_else(|| PyValueError::new_err("unrecognized trajectory header"))?
    } else {
        self::format(format)?
    };
    let frames = read_frames_with_convention(data, fmt, &TrajectoryLimits::default(), angles)
        .map_err(PyValueError::new_err)?;
    frames.into_iter().map(|f| frame_dict(py, f)).collect()
}

/// Read frames and report TRR fields omitted by the common frame format.
/// This is not a complete audit of XTC or DCD headers or numeric precision.
#[pyfunction]
#[pyo3(signature = (data, format, *, dcd_cell_angles = "cosines"))]
fn read_trajectory_with_source_losses<'py>(
    py: Python<'py>,
    data: &[u8],
    format: &str,
    dcd_cell_angles: &str,
) -> PyResult<(Vec<Bound<'py, PyDict>>, Vec<(usize, &'static str)>)> {
    let angles = match dcd_cell_angles {
        "cosines" => CellAngles::Cosines,
        "degrees" => CellAngles::Degrees,
        _ => {
            return Err(PyValueError::new_err(
                "dcd_cell_angles must be 'cosines' or 'degrees'",
            ));
        }
    };
    let fmt = if format.eq_ignore_ascii_case("auto") {
        TrajectoryFormat::detect(data)
            .ok_or_else(|| PyValueError::new_err("unrecognized trajectory header"))?
    } else {
        self::format(format)?
    };
    let (frames, losses) =
        read_frames_with_source_losses(data, fmt, &TrajectoryLimits::default(), angles)
            .map_err(PyValueError::new_err)?;
    let frames = frames
        .into_iter()
        .map(|frame| frame_dict(py, frame))
        .collect::<PyResult<_>>()?;
    let losses = losses
        .into_iter()
        .map(|loss| {
            use chematic_trajectory::bytes_io::TrrSourceField;
            (
                loss.frame_index,
                match loss.field {
                    TrrSourceField::Lambda => "lambda",
                    TrrSourceField::Virial => "virial",
                    TrrSourceField::Pressure => "pressure",
                },
            )
        })
        .collect();
    Ok((frames, losses))
}

/// Write frames (dicts as returned by :func:`read_trajectory`) as XTC, TRR or
/// DCD bytes. Data a format cannot store (velocities or forces in XTC/DCD) is
/// refused, not dropped. TRR needs ``step`` and ``time_ps`` on every frame.
/// DCD keeps the cell as lengths and angles (standard orientation on reading).
/// Use ``require_metadata=True`` to refuse DCD output that would omit per-frame
/// step or time. Numeric precision differences are not included in this check.
#[pyfunction]
#[pyo3(signature = (frames, format, *, xtc_precision = 1000.0, trr_double = false, trr_lambda = 0.0, dcd_first_step = 0, dcd_stride = 1, dcd_delta_akma = 0.020_454_83, require_metadata = false))]
#[allow(clippy::too_many_arguments)]
fn write_trajectory<'py>(
    py: Python<'py>,
    frames: Vec<Bound<'py, PyDict>>,
    format: &str,
    xtc_precision: f32,
    trr_double: bool,
    trr_lambda: f64,
    dcd_first_step: i32,
    dcd_stride: i32,
    dcd_delta_akma: f32,
    require_metadata: bool,
) -> PyResult<Bound<'py, PyBytes>> {
    let fmt = self::format(format)?;
    let frames: Vec<Frame> = frames.iter().map(dict_frame).collect::<PyResult<_>>()?;
    let settings = TrajectoryWriteSettings {
        xtc_precision,
        trr_double,
        trr_lambda,
        dcd_first_step,
        dcd_stride,
        dcd_delta_akma,
    };
    let bytes = if require_metadata {
        write_frames_lossless_metadata(&frames, fmt, &settings, &TrajectoryLimits::default())
    } else {
        write_frames(&frames, fmt, &settings, &TrajectoryLimits::default())
    }
    .map_err(PyValueError::new_err)?;
    Ok(PyBytes::new(py, &bytes))
}

/// Return `(frame_index, field)` entries for metadata omitted by the output format.
/// Does not report numeric precision changes or validate the complete frame.
#[pyfunction]
fn trajectory_metadata_losses(
    frames: Vec<Bound<'_, PyDict>>,
    format: &str,
) -> PyResult<Vec<(usize, &'static str)>> {
    let format = self::format(format)?;
    let frames: Vec<Frame> = frames.iter().map(dict_frame).collect::<PyResult<_>>()?;
    Ok(metadata_losses(&frames, format)
        .into_iter()
        .map(|loss| {
            use chematic_trajectory::bytes_io::LostFrameMetadata;
            (
                loss.frame_index,
                match loss.field {
                    LostFrameMetadata::Step => "step",
                    LostFrameMetadata::Time => "time_ps",
                },
            )
        })
        .collect())
}

pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyTrajectoryAtomSelection>()?;
    module.add_function(wrap_pyfunction!(read_trajectory, module)?)?;
    let read_with_losses = wrap_pyfunction!(read_trajectory_with_source_losses, module)?;
    module.add_function(read_with_losses)?;
    module.add_function(wrap_pyfunction!(write_trajectory, module)?)?;
    module.add_function(wrap_pyfunction!(trajectory_metadata_losses, module)?)?;
    Ok(())
}
