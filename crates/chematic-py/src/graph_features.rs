use ndarray::Array2;
use numpy::IntoPyArray;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use crate::Mol;

/// Batch molecule graphs using the documented `chematic-graph-v1` schema.
/// Returns atom_features (N, 6), edge_index (2, E), edge_features (E, 2),
/// and graph_ptr (molecule_count + 1), all NumPy int64 arrays, as well as
/// schema_version and column names. Graphs have no inter-molecule bonds.
/// Stored directional annotations are not assigned CIP stereochemistry.
#[pyfunction]
fn molecular_graph_batch<'py>(
    py: Python<'py>,
    molecules: &Bound<'py, PyList>,
) -> PyResult<Bound<'py, PyDict>> {
    use chematic_fp::graph_features::{
        ATOM_COLUMNS, BOND_COLUMNS, GraphLimits, SCHEMA_VERSION, graph_batch,
    };
    const LIMITS: GraphLimits = GraphLimits {
        max_molecules: 1024,
        max_atoms: 100_000,
        max_directed_edges: 1_000_000,
    };
    if molecules.len() > LIMITS.max_molecules {
        return Err(PyValueError::new_err("too many molecules"));
    }
    let mut owned = Vec::with_capacity(molecules.len());
    for item in molecules.iter() {
        let mol: PyRef<'_, Mol> = item.extract()?;
        owned.push(mol.inner.clone());
    }
    let refs: Vec<_> = owned.iter().map(|m| m.as_ref()).collect();
    let batch = graph_batch(&refs, LIMITS).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let n = batch.atom_features.len();
    let e = batch.edge_index.len();
    let atoms: Vec<_> = batch.atom_features.into_iter().flatten().collect();
    let edges: Vec<i64> = batch
        .edge_index
        .iter()
        .map(|v| v[0] as i64)
        .chain(batch.edge_index.iter().map(|v| v[1] as i64))
        .collect();
    let bonds: Vec<_> = batch.edge_features.into_iter().flatten().collect();
    let ptr: Vec<i64> = batch.graph_ptr.into_iter().map(|v| v as i64).collect();
    let output = PyDict::new(py);
    output.set_item("schema_version", SCHEMA_VERSION)?;
    output.set_item("atom_columns", ATOM_COLUMNS)?;
    output.set_item("bond_columns", BOND_COLUMNS)?;
    output.set_item(
        "atom_features",
        Array2::from_shape_vec((n, 6), atoms)
            .unwrap()
            .into_pyarray(py),
    )?;
    output.set_item(
        "edge_index",
        Array2::from_shape_vec((2, e), edges)
            .unwrap()
            .into_pyarray(py),
    )?;
    output.set_item(
        "edge_features",
        Array2::from_shape_vec((e, 2), bonds)
            .unwrap()
            .into_pyarray(py),
    )?;
    output.set_item("graph_ptr", ptr.into_pyarray(py))?;
    Ok(output)
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(molecular_graph_batch, module)?)
}
