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
/// Evaluate classical point-charge potential on a grid. Positions are in Å,
/// charges in elementary-charge units, and grid values in volts. This does not
/// calculate an electronic density or include periodic images.
#[pyfunction]
#[pyo3(signature = (positions, charges, origin, axes, shape, *, epsilon_r=1.0, max_points=1_000_000, max_interactions=100_000_000))]
#[allow(clippy::too_many_arguments)]
fn point_charge_potential_grid(
    py: Python<'_>,
    positions: Vec<[f64; 3]>,
    charges: Vec<f64>,
    origin: [f64; 3],
    axes: [[f64; 3]; 3],
    shape: [usize; 3],
    epsilon_r: f64,
    max_points: usize,
    max_interactions: usize,
) -> PyResult<crate::volumetric::PyVolumetricGrid> {
    if positions.len() != charges.len() {
        return Err(PyValueError::new_err(
            "positions and charges must have the same length",
        ));
    }
    let sites = positions
        .into_iter()
        .zip(charges)
        .map(
            |(position, charge_e)| chematic_surface::electrostatic::ChargeSite {
                position,
                charge_e,
            },
        )
        .collect::<Vec<_>>();
    let grid = py
        .detach(move || {
            chematic_surface::electrostatic::point_charge_potential_grid(
                &sites,
                origin,
                axes,
                shape,
                epsilon_r,
                max_points,
                max_interactions,
            )
        })
        .map_err(|error| PyValueError::new_err(format!("point-charge potential: {error:?}")))?;
    Ok(crate::volumetric::PyVolumetricGrid { inner: grid })
}

pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(surface_mesh_metrics, module)?)?;
    module.add_function(wrap_pyfunction!(point_charge_potential_grid, module)?)?;
    Ok(())
}
