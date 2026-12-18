//! Bounded whole-file GRO trajectory records for Python.
use chematic_mol::{GroParseLimits, parse_gro_with_limits};
use chematic_trajectory::gro::GroTrajectoryReader;
use chematic_trajectory::gro_write::GroTrajectoryWriter;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::io::Cursor;

const MAX_BYTES: usize = 64 * 1024 * 1024;
const MAX_FRAMES: usize = 100_000;

fn strict_keys(dict: &Bound<'_, PyDict>, allowed: &[&str]) -> PyResult<()> {
    for (key, _) in dict.iter() {
        let name: &str = key
            .extract()
            .map_err(|_| PyValueError::new_err("GRO: keys must be strings"))?;
        if !allowed.contains(&name) {
            return Err(PyValueError::new_err(format!(
                "GRO: unknown field {name:?}"
            )));
        }
    }
    Ok(())
}

/// Read concatenated GRO records into common frames and their source text.
#[pyfunction]
fn read_gro_trajectory<'py>(py: Python<'py>, text: &str) -> PyResult<Vec<Bound<'py, PyDict>>> {
    if text.len() > MAX_BYTES {
        return Err(PyValueError::new_err("GRO: input exceeds byte limit"));
    }
    let reader = GroTrajectoryReader::new(
        Cursor::new(text.as_bytes()),
        GroParseLimits::default(),
        MAX_BYTES as u64,
        MAX_FRAMES,
    );
    let mut records = Vec::new();
    for result in reader {
        let item = result.map_err(|e| PyValueError::new_err(format!("GRO: {e:?}")))?;
        let record = PyDict::new(py);
        record.set_item("frame", crate::trajectory_io::frame_dict(py, item.frame)?)?;
        record.set_item("source_text", item.source.source_text)?;
        records.push(record);
    }
    Ok(records)
}

/// Write GRO records using each source frame's labels and title.
#[pyfunction]
#[pyo3(signature = (records, *, precision = 3))]
fn write_gro_trajectory(records: Vec<Bound<'_, PyDict>>, precision: usize) -> PyResult<String> {
    if records.is_empty() {
        return Err(PyValueError::new_err("GRO: no frames"));
    }
    if records.len() > MAX_FRAMES {
        return Err(PyValueError::new_err("GRO: frame limit"));
    }
    let limits = GroParseLimits::default();
    let mut writer =
        GroTrajectoryWriter::new(Vec::new(), limits, precision, MAX_BYTES as u64, MAX_FRAMES)
            .map_err(|e| PyValueError::new_err(format!("GRO: {e:?}")))?;
    let mut source_bytes = 0usize;
    for record in records {
        strict_keys(&record, &["frame", "source_text"])?;
        let source_value = record
            .get_item("source_text")?
            .ok_or_else(|| PyValueError::new_err("GRO: missing source_text"))?;
        let source: &str = source_value.extract()?;
        source_bytes = source_bytes
            .checked_add(source.len())
            .ok_or_else(|| PyValueError::new_err("GRO: source byte limit"))?;
        if source_bytes > MAX_BYTES {
            return Err(PyValueError::new_err("GRO: source byte limit"));
        }
        let template = parse_gro_with_limits(source, &limits)
            .map_err(|e| PyValueError::new_err(format!("GRO: {e}")))?;
        let frame_value = record
            .get_item("frame")?
            .ok_or_else(|| PyValueError::new_err("GRO: missing frame"))?;
        let dict = frame_value.cast::<PyDict>()?;
        strict_keys(
            dict,
            &[
                "positions",
                "velocities",
                "forces",
                "cell",
                "time_ps",
                "step",
            ],
        )?;
        let frame = crate::trajectory_io::dict_frame(dict)?;
        writer
            .write_projected(&template, &frame)
            .map_err(|e| PyValueError::new_err(format!("GRO: {e:?}")))?;
    }
    String::from_utf8(writer.into_inner())
        .map_err(|_| PyValueError::new_err("GRO: output is not UTF-8"))
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(read_gro_trajectory, module)?)?;
    module.add_function(wrap_pyfunction!(write_gro_trajectory, module)?)?;
    Ok(())
}
