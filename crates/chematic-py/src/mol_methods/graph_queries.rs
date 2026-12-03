use super::*;

#[pymethods]
impl Mol {
    /// RDKit-compatible adjacency in sanitized RDKit atom order.
    /// Weighted dative entries are asymmetric. Only empty_value=0 is supported.
    /// Input caps: 1024 atoms / 16384 bonds, before model preparation.
    #[pyo3(signature = (use_bo = false, *, empty_value = 0))]
    fn rdkit_adjacency_matrix(&self, use_bo: bool, empty_value: i32) -> PyResult<Vec<Vec<f64>>> {
        chematic_smiles::rdkit_adjacency_matrix(&self.inner, use_bo, empty_value)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// NumPy-backed adjacency without intermediate Python number objects.
    #[pyo3(signature = (use_bo = false))]
    fn _compat_adjacency_matrix<'py>(
        &self,
        py: Python<'py>,
        use_bo: bool,
    ) -> PyResult<Bound<'py, PyAny>> {
        use numpy::{IntoPyArray, ndarray::Array2};
        let (values, n) = chematic_smiles::rdkit_adjacency_matrix_flat(&self.inner, use_bo, 0)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        if use_bo {
            Ok(Array2::from_shape_vec((n, n), values)
                .expect("matrix shape")
                .into_pyarray(py)
                .into_any())
        } else {
            let ints: Vec<i32> = values.into_iter().map(|value| value as i32).collect();
            Ok(Array2::from_shape_vec((n, n), ints)
                .expect("matrix shape")
                .into_pyarray(py)
                .into_any())
        }
    }

    /// NumPy-backed topological distances without intermediate Python lists.
    #[pyo3(signature = (use_bo = false, use_atom_wts = false))]
    fn _compat_distance_matrix<'py>(
        &self,
        py: Python<'py>,
        use_bo: bool,
        use_atom_wts: bool,
    ) -> PyResult<Bound<'py, numpy::PyArray2<f64>>> {
        use numpy::{IntoPyArray, ndarray::Array2};
        let (values, n) =
            chematic_smiles::rdkit_distance_matrix_flat(&self.inner, use_bo, use_atom_wts)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(Array2::from_shape_vec((n, n), values)
            .expect("matrix shape")
            .into_pyarray(py))
    }

    /// Unweighted shortest path, including endpoints in sanitized RDKit order.
    /// Disconnected endpoints return []; equal/invalid endpoints raise ValueError.
    /// Ties follow RDKit bond-index neighbor order. Input caps match adjacency.
    fn rdkit_shortest_path(&self, start: usize, end: usize) -> PyResult<Vec<usize>> {
        chematic_smiles::rdkit_shortest_path(&self.inner, start, end)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }
}
