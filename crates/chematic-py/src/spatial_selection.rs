use numpy::PyReadonlyArray2;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyList;

const MAX_POINTS: usize = 100_000;
const MAX_PAIRS: usize = 10_000_000;
const MAX_EDGES: usize = 1_000_000;
fn points(array: &PyReadonlyArray2<'_, f64>) -> PyResult<Vec<[f64; 3]>> {
    let a = array.as_array();
    if a.shape()[1] != 3 || a.shape()[0] > MAX_POINTS {
        return Err(PyValueError::new_err(
            "coordinates must have shape (N, 3) with N <= 100000",
        ));
    }
    Ok(a.rows().into_iter().map(|r| [r[0], r[1], r[2]]).collect())
}
fn indices(list: &Bound<'_, PyList>) -> PyResult<Vec<usize>> {
    if list.len() > MAX_POINTS {
        return Err(PyValueError::new_err("selection too large"));
    }
    list.extract()
}
fn limits(
    max_pair_checks: usize,
    max_edges: usize,
) -> PyResult<chematic_3d::radius_graph::RadiusGraphLimits> {
    if max_pair_checks > MAX_PAIRS || max_edges > MAX_EDGES {
        return Err(PyValueError::new_err(
            "requested limits exceed supported maximum",
        ));
    }
    Ok(chematic_3d::radius_graph::RadiusGraphLimits {
        max_points: MAX_POINTS,
        max_candidate_pairs: max_pair_checks,
        max_edges,
    })
}
/// Return sorted (reference index, candidate index, distance) contacts in a
/// non-periodic coordinate array. Both selections contain unique atom indices.
#[pyfunction]
#[pyo3(signature=(coordinates, references, candidates, cutoff, include_self=false, max_pair_checks=10_000_000, max_edges=1_000_000))]
fn spatial_contacts(
    coordinates: PyReadonlyArray2<'_, f64>,
    references: &Bound<'_, PyList>,
    candidates: &Bound<'_, PyList>,
    cutoff: f64,
    include_self: bool,
    max_pair_checks: usize,
    max_edges: usize,
) -> PyResult<Vec<(usize, usize, f64)>> {
    let result = chematic_3d::spatial_selection::contacts_within(
        &points(&coordinates)?,
        &indices(references)?,
        &indices(candidates)?,
        cutoff,
        include_self,
        limits(max_pair_checks, max_edges)?,
    )
    .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(result
        .into_iter()
        .map(|e| (e.source, e.target, e.distance))
        .collect())
}
/// Return sorted unique candidate indices within cutoff of a reference atom.
#[pyfunction]
#[pyo3(signature=(coordinates, references, candidates, cutoff, include_self=false, max_pair_checks=10_000_000, max_edges=1_000_000))]
fn select_within(
    coordinates: PyReadonlyArray2<'_, f64>,
    references: &Bound<'_, PyList>,
    candidates: &Bound<'_, PyList>,
    cutoff: f64,
    include_self: bool,
    max_pair_checks: usize,
    max_edges: usize,
) -> PyResult<Vec<usize>> {
    let contacts = spatial_contacts(
        coordinates,
        references,
        candidates,
        cutoff,
        include_self,
        max_pair_checks,
        max_edges,
    )?;
    let mut selected: Vec<_> = contacts.into_iter().map(|(_, j, _)| j).collect();
    selected.sort_unstable();
    selected.dedup();
    Ok(selected)
}
/// For each reference, return (nearest candidate index, distance) or None.
/// Ties use the smallest candidate index. Results follow reference order.
#[pyfunction]
#[pyo3(signature=(coordinates, references, candidates, include_self=false, max_pair_checks=10_000_000))]
fn nearest_atoms(
    coordinates: PyReadonlyArray2<'_, f64>,
    references: &Bound<'_, PyList>,
    candidates: &Bound<'_, PyList>,
    include_self: bool,
    max_pair_checks: usize,
) -> PyResult<Vec<Option<(usize, f64)>>> {
    if max_pair_checks > MAX_PAIRS {
        return Err(PyValueError::new_err(
            "requested pair limit exceeds supported maximum",
        ));
    }
    let result = chematic_3d::spatial_selection::nearest_neighbors(
        &points(&coordinates)?,
        &indices(references)?,
        &indices(candidates)?,
        include_self,
        MAX_POINTS,
        max_pair_checks,
    )
    .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(result
        .into_iter()
        .map(|v| v.map(|e| (e.target, e.distance)))
        .collect())
}
pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(spatial_contacts, module)?)?;
    module.add_function(wrap_pyfunction!(select_within, module)?)?;
    module.add_function(wrap_pyfunction!(nearest_atoms, module)?)
}
