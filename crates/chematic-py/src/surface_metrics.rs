//! Python access to validated surface-mesh geometry.
use pyo3::{exceptions::PyValueError, prelude::*, types::PyDict};

/// Area, area-weighted vertex normals and signed volume, when the mesh is
/// consistently edge-closed. No self-intersection or shell-nesting test is
/// performed. Open or inconsistently oriented meshes return None for volume.
#[pyfunction]
fn surface_mesh_metrics<'py>(
    py: Python<'py>,
    vertices: Vec<[f64; 3]>,
    triangles: Vec<[usize; 3]>,
) -> PyResult<Bound<'py, PyDict>> {
    if vertices.len() > 1_000_000 || triangles.len() > 1_000_000 {
        return Err(PyValueError::new_err(
            "mesh exceeds vertex or triangle limit",
        ));
    }
    let metrics = chematic_surface::mesh::Mesh {
        vertices,
        triangles,
    }
    .metrics()
    .map_err(|e| PyValueError::new_err(format!("surface mesh: {e:?}")))?;
    let result = PyDict::new(py);
    result.set_item("area", metrics.area)?;
    result.set_item("vertex_normals", metrics.vertex_normals)?;
    result.set_item("signed_volume", metrics.signed_volume)?;
    Ok(result)
}
pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(surface_mesh_metrics, module)?)?;
    Ok(())
}
