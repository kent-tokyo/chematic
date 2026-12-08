use ndarray::Array2;
use numpy::{IntoPyArray, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Construct a directed, non-periodic radius graph from an (N, 3) float64
/// NumPy array. Distances are inclusive; coincident distinct points are kept,
/// self loops are excluded. Results are sorted by (source, target).
/// Returns NumPy arrays: edge_index (2, E, int64), displacement (E, 3,
/// float64), and distance (E, float64). Limits raise ValueError without a
/// partial result. Coordinates and cutoff use the same caller-chosen units.
#[pyfunction]
#[pyo3(signature = (coordinates, cutoff, max_candidate_pairs=10_000_000, max_edges=1_000_000))]
fn radius_graph<'py>(
    py: Python<'py>,
    coordinates: PyReadonlyArray2<'py, f64>,
    cutoff: f64,
    max_candidate_pairs: usize,
    max_edges: usize,
) -> PyResult<Bound<'py, PyDict>> {
    const MAX_POINTS: usize = 100_000;
    if max_candidate_pairs > 10_000_000 || max_edges > 1_000_000 {
        return Err(PyValueError::new_err(
            "requested graph limits exceed the supported maximum",
        ));
    }
    let input = coordinates.as_array();
    if input.shape()[1] != 3 || input.shape()[0] > MAX_POINTS {
        return Err(PyValueError::new_err(
            "coordinates must have shape (N, 3) with N <= 100000",
        ));
    }
    let points: Vec<[f64; 3]> = input
        .rows()
        .into_iter()
        .map(|r| [r[0], r[1], r[2]])
        .collect();
    let limits = chematic_3d::radius_graph::RadiusGraphLimits {
        max_points: MAX_POINTS,
        max_candidate_pairs,
        max_edges,
    };
    let edges = chematic_3d::radius_graph::radius_graph(&points, cutoff, limits)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let n = edges.len();
    let indices: Vec<i64> = edges
        .iter()
        .map(|e| e.source as i64)
        .chain(edges.iter().map(|e| e.target as i64))
        .collect();
    let offsets: Vec<f64> = edges.iter().flat_map(|e| e.displacement).collect();
    let distances: Vec<f64> = edges.iter().map(|e| e.distance).collect();
    let output = PyDict::new(py);
    output.set_item(
        "edge_index",
        Array2::from_shape_vec((2, n), indices)
            .unwrap()
            .into_pyarray(py),
    )?;
    output.set_item(
        "displacement",
        Array2::from_shape_vec((n, 3), offsets)
            .unwrap()
            .into_pyarray(py),
    )?;
    output.set_item("distance", distances.into_pyarray(py))?;
    Ok(output)
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(radius_graph, module)?)?;
    crate::spatial_selection::register(module)
}
