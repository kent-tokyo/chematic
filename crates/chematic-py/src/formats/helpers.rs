use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Stable, typed reason string for a [`chematic_perception::StereoDiagnostic`]
/// -- never a free-form message (see `docs/rfcs/stereo2d_reader_integration_rfc.md`).
pub(crate) fn stereo_reason_str(
    reason: chematic_perception::StereoRejectionReason,
) -> &'static str {
    use chematic_perception::StereoRejectionReason::*;
    match reason {
        ContradictoryWedges => "contradictory_wedges",
        MissingCoordinate => "missing_coordinate",
        DegenerateGeometry => "degenerate_geometry",
        UnsupportedCoordination => "unsupported_coordination",
    }
}

pub(crate) fn stereo_diagnostics_to_py<'py>(
    py: Python<'py>,
    diagnostics: &[chematic_perception::StereoDiagnostic],
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    diagnostics
        .iter()
        .map(|d| {
            let dict = PyDict::new(py);
            dict.set_item("atom_idx", d.atom.0)?;
            dict.set_item("reason", stereo_reason_str(d.reason))?;
            Ok(dict)
        })
        .collect()
}

pub(crate) fn bitvec2048_to_bytes(fp: &chematic_fp::bitvec::BitVec2048) -> Vec<u8> {
    fp.to_le_bytes().to_vec()
}

/// Fast extraction for ordinary Python lists of float triples. Other input
/// shapes use PyO3's normal extractor and preserve its error behavior.
pub(crate) fn extract_coordinate_rows(obj: &Bound<'_, PyAny>) -> PyResult<Vec<[f64; 3]>> {
    use pyo3::types::{PyFloat, PyList};
    let fast = || -> Option<Vec<[f64; 3]>> {
        let outer = obj.cast_exact::<PyList>().ok()?;
        let mut result = Vec::with_capacity(outer.len());
        for row in outer.iter() {
            let list = row.cast_exact::<PyList>().ok()?;
            if list.len() != 3 {
                return None;
            }
            let mut values = [0.0; 3];
            for (i, item) in list.iter().enumerate() {
                values[i] = item.cast_exact::<PyFloat>().ok()?.value();
            }
            result.push(values);
        }
        Some(result)
    };
    match fast() {
        Some(values) => Ok(values),
        None => obj.extract(),
    }
}

pub(crate) fn flat_to_coords3d(coords: &[[f64; 3]]) -> chematic_3d::Coords3D {
    chematic_3d::Coords3D {
        points: coords
            .iter()
            .map(|c| chematic_3d::Point3::new(c[0], c[1], c[2]))
            .collect(),
    }
}

/// Validate coordinates at the public Python boundary. Most 3D kernels index
/// coordinates by molecule atom index, so a
/// short vector would otherwise surface as a Rust panic instead of a Python
/// input error.
pub(crate) fn validate_coordinate_rows(
    mol: &chematic_core::Molecule,
    coords: &[[f64; 3]],
) -> PyResult<()> {
    if coords.len() != mol.atom_count() {
        return Err(PyValueError::new_err(format!(
            "expected {} coordinates, got {}",
            mol.atom_count(),
            coords.len()
        )));
    }
    if coords.iter().flatten().any(|value| !value.is_finite()) {
        return Err(PyValueError::new_err("coordinates must all be finite"));
    }
    Ok(())
}

pub(crate) fn checked_coords3d(
    mol: &chematic_core::Molecule,
    coords: &[[f64; 3]],
) -> PyResult<chematic_3d::Coords3D> {
    validate_coordinate_rows(mol, coords)?;
    Ok(flat_to_coords3d(coords))
}

pub(super) fn output_limit(value: &Bound<'_, PyAny>) -> PyResult<usize> {
    if value.is_instance_of::<pyo3::types::PyBool>()
        || !value.is_instance_of::<pyo3::types::PyInt>()
    {
        return Err(PyValueError::new_err(
            "max_output_bytes must be an integer excluding bool",
        ));
    }
    let size: usize = value.extract()?;
    if size == 0 || size > 64 * 1024 * 1024 {
        return Err(PyValueError::new_err("max_output_bytes must be 1..=64 MiB"));
    }
    Ok(size)
}
