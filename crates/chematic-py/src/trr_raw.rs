//! TRR-specific frames without projection to the common trajectory model.
use chematic_trajectory::bytes_io::TrajectoryLimits;
use chematic_trajectory::trr::{TrrFrame, TrrReader};
use chematic_trajectory::trr_write::{Precision, TrrWriter};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};

fn err(error: impl std::fmt::Debug) -> PyErr {
    PyValueError::new_err(format!("TRR: {error:?}"))
}

/// Read TRR frames, retaining lambda, virial, pressure and real-number width.
/// Positions/cell use Å, velocities Å/ps, and forces kJ/(mol nm). Virial and
/// pressure values are returned as stored. No byte-identical roundtrip is
/// promised: legacy blocks and the original header's nre are not retained.
#[pyfunction]
fn read_trr_native<'py>(py: Python<'py>, data: &[u8]) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let limits = TrajectoryLimits::default();
    if data.len() as u64 > limits.max_bytes {
        return Err(PyValueError::new_err("TRR: input exceeds byte limit"));
    }
    let mut reader = TrrReader::new(data, limits.max_bytes, limits.max_atoms, limits.max_frames);
    let mut out = Vec::new();
    while let Some(frame) = reader.next() {
        let frame = frame.map_err(err)?;
        let d = PyDict::new(py);
        d.set_item("positions", frame.positions)?;
        d.set_item("velocities", frame.velocities)?;
        d.set_item("forces", frame.forces)?;
        d.set_item("cell", frame.cell)?;
        d.set_item("virial", frame.virial)?;
        d.set_item("pressure", frame.pressure)?;
        d.set_item("step", frame.step)?;
        d.set_item("time_ps", frame.time_ps)?;
        d.set_item("lambda", frame.lambda)?;
        let precision = match reader.last_precision_bytes() {
            Some(4) => "single",
            Some(8) => "double",
            _ => return Err(PyValueError::new_err("TRR: missing frame precision")),
        };
        d.set_item("precision", precision)?;
        out.push(d);
    }
    Ok(out)
}

fn frame_from_dict(d: &Bound<'_, PyDict>) -> PyResult<(TrrFrame, Precision)> {
    const KEYS: &[&str] = &[
        "positions",
        "velocities",
        "forces",
        "cell",
        "virial",
        "pressure",
        "step",
        "time_ps",
        "lambda",
        "precision",
    ];
    for (key, _) in d.iter() {
        let name: &str = key
            .extract()
            .map_err(|_| PyValueError::new_err("TRR: frame keys must be strings"))?;
        if !KEYS.contains(&name) {
            return Err(PyValueError::new_err(format!(
                "TRR: unknown field {name:?}"
            )));
        }
    }
    fn optional<'py, T: FromPyObjectOwned<'py>>(
        d: &Bound<'py, PyDict>,
        key: &str,
    ) -> PyResult<Option<T>> {
        match d.get_item(key)? {
            Some(value) if !value.is_none() => Ok(Some(value.extract().map_err(Into::into)?)),
            _ => Ok(None),
        }
    }
    fn required<'py, T: FromPyObjectOwned<'py>>(d: &Bound<'py, PyDict>, key: &str) -> PyResult<T> {
        optional(d, key)?.ok_or_else(|| PyValueError::new_err(format!("TRR: missing {key}")))
    }
    let precision = match required::<String>(d, "precision")?.as_str() {
        "single" => Precision::Single,
        "double" => Precision::Double,
        _ => {
            return Err(PyValueError::new_err(
                "TRR: precision must be 'single' or 'double'",
            ));
        }
    };
    Ok((
        TrrFrame {
            positions: optional(d, "positions")?,
            velocities: optional(d, "velocities")?,
            forces: optional(d, "forces")?,
            cell: optional(d, "cell")?,
            virial: optional(d, "virial")?,
            pressure: optional(d, "pressure")?,
            step: required(d, "step")?,
            time_ps: required(d, "time_ps")?,
            lambda: required(d, "lambda")?,
        },
        precision,
    ))
}

/// Write TRR-native frame dictionaries using each frame's `precision` setting.
#[pyfunction]
fn write_trr_native<'py>(
    py: Python<'py>,
    frames: Vec<Bound<'py, PyDict>>,
) -> PyResult<Bound<'py, PyBytes>> {
    let limits = TrajectoryLimits::default();
    if frames.is_empty() {
        return Err(PyValueError::new_err("TRR: no frames"));
    }
    let mut writer = TrrWriter::new(
        Vec::new(),
        Precision::Single,
        limits.max_atoms,
        limits.max_frames,
        limits.max_bytes as usize,
        limits.max_bytes,
    );
    for d in frames {
        let (frame, precision) = frame_from_dict(&d)?;
        writer.set_precision(precision);
        writer.write_frame(&frame).map_err(err)?;
    }
    Ok(PyBytes::new(py, &writer.into_inner()))
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(read_trr_native, module)?)?;
    module.add_function(wrap_pyfunction!(write_trr_native, module)?)?;
    Ok(())
}
