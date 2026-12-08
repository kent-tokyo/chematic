use crate::Mol;
use numpy::PyReadonlyArray2;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

const MAX_ATOMS: usize = 4096;
const MAX_RING: usize = 64;
fn points(array: &PyReadonlyArray2<'_, f64>) -> PyResult<Vec<[f64; 3]>> {
    let a = array.as_array();
    if a.shape()[1] != 3 || a.shape()[0] > MAX_ATOMS {
        return Err(PyValueError::new_err(
            "coordinates must have shape (N, 3), N <= 4096",
        ));
    }
    Ok(a.rows().into_iter().map(|r| [r[0], r[1], r[2]]).collect())
}
fn ring(list: &Bound<'_, PyList>) -> PyResult<Vec<usize>> {
    if list.len() > MAX_RING {
        return Err(PyValueError::new_err("ring has too many atoms"));
    }
    list.extract()
}
/// Aromatic ring geometry using chematic's ring model. Positions must match
/// molecule atom order. The selected normal is not a least-squares plane;
/// nonplanar rings beyond the caller's tolerance fail.
#[pyfunction]
fn aromatic_ring_geometries<'py>(
    py: Python<'py>,
    mol: PyRef<'_, Mol>,
    coordinates: PyReadonlyArray2<'_, f64>,
    planarity_tolerance: f64,
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    let geometries = chematic_3d::aromatic_geometry::aromatic_rings(
        &mol.inner,
        &points(&coordinates)?,
        planarity_tolerance,
        MAX_ATOMS,
        4096,
        MAX_RING,
    )
    .map_err(|e| PyValueError::new_err(e.to_string()))?;
    geometries
        .into_iter()
        .map(|g| {
            let d = PyDict::new(py);
            d.set_item("atoms", g.atoms)?;
            d.set_item("centroid", g.centroid)?;
            d.set_item("normal", g.normal)?;
            d.set_item("max_plane_deviation", g.max_plane_deviation)?;
            Ok(d)
        })
        .collect()
}
/// Geometric parallel-stacking assessment for two caller-supplied ring atom
/// sets. A positive result is a threshold test, not an interaction energy.
#[pyfunction]
#[allow(clippy::too_many_arguments)] // Keep each scientific threshold named in Python.
fn ring_stacking_geometry<'py>(
    py: Python<'py>,
    coordinates: PyReadonlyArray2<'_, f64>,
    ring_a: &Bound<'_, PyList>,
    ring_b: &Bound<'_, PyList>,
    planarity_tolerance: f64,
    max_centroid_distance: f64,
    max_normal_angle_degrees: f64,
    max_lateral_offset: f64,
) -> PyResult<Bound<'py, PyDict>> {
    use chematic_3d::aromatic_geometry::{StackingCriteria, ring_geometry, stacking_geometry};
    let coords = points(&coordinates)?;
    let ids_a = ring(ring_a)?;
    let ids_b = ring(ring_b)?;
    if ids_a.iter().any(|i| ids_b.contains(i)) {
        return Err(PyValueError::new_err("ring atom sets must be disjoint"));
    }
    let a = ring_geometry(&coords, &ids_a, planarity_tolerance, MAX_RING)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let b = ring_geometry(&coords, &ids_b, planarity_tolerance, MAX_RING)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let criteria = StackingCriteria {
        max_centroid_distance,
        max_normal_angle_degrees,
        max_lateral_offset,
    };
    let result =
        stacking_geometry(&a, &b, criteria).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let d = PyDict::new(py);
    d.set_item("centroid_distance", result.centroid_distance)?;
    d.set_item("normal_angle_degrees", result.normal_angle_degrees)?;
    d.set_item("lateral_offset_a", result.lateral_offset_a)?;
    d.set_item("lateral_offset_b", result.lateral_offset_b)?;
    d.set_item("parallel_candidate", result.parallel_candidate)?;
    d.set_item("max_centroid_distance", criteria.max_centroid_distance)?;
    d.set_item(
        "max_normal_angle_degrees",
        criteria.max_normal_angle_degrees,
    )?;
    d.set_item("max_lateral_offset", criteria.max_lateral_offset)?;
    Ok(d)
}
pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(aromatic_ring_geometries, m)?)?;
    m.add_function(wrap_pyfunction!(ring_stacking_geometry, m)?)
}
