//! RDKit-compatible grid shape scores (`rdShapeHelpers`).

use crate::Mol;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

#[allow(clippy::too_many_arguments)]
fn grid_options(
    grid_spacing: f64,
    bits_per_point: u32,
    vdw_scale: f64,
    step_size: f64,
    max_layers: i32,
    ignore_hs: bool,
) -> chematic_3d::RdkitShapeGridOptions {
    chematic_3d::RdkitShapeGridOptions {
        grid_spacing,
        bits_per_point,
        vdw_scale,
        step_size,
        max_layers,
        ignore_hs,
    }
}

fn shape_err(e: chematic_3d::RdkitShapeError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

/// RDKit ``rdShapeHelpers.ShapeTanimotoDist`` on given coordinates.
///
/// Coordinates are one row per atom (explicit H included). Shapes are
/// compared where they are: align first if wanted. ``bits_per_point`` is
/// 1, 2, 4, 8 or 16 (RDKit ``TWOBITVALUE`` = 2).
#[pyfunction]
#[pyo3(signature = (mol1, coords1, mol2, coords2, *, grid_spacing=0.5, bits_per_point=2, vdw_scale=0.8, step_size=0.25, max_layers=-1, ignore_hs=true))]
#[allow(clippy::too_many_arguments)]
fn rdkit_shape_tanimoto_dist(
    mol1: &Mol,
    coords1: Vec<[f64; 3]>,
    mol2: &Mol,
    coords2: Vec<[f64; 3]>,
    grid_spacing: f64,
    bits_per_point: u32,
    vdw_scale: f64,
    step_size: f64,
    max_layers: i32,
    ignore_hs: bool,
) -> PyResult<f64> {
    let o = grid_options(
        grid_spacing,
        bits_per_point,
        vdw_scale,
        step_size,
        max_layers,
        ignore_hs,
    );
    chematic_3d::rdkit_shape_tanimoto_distance(&mol1.inner, &coords1, &mol2.inner, &coords2, &o)
        .map_err(shape_err)
}

/// RDKit ``rdShapeHelpers.ShapeProtrudeDist`` (grid spacing fixed at 0.5 Å,
/// as in RDKit's molecule-level function).
#[pyfunction]
#[pyo3(signature = (mol1, coords1, mol2, coords2, *, bits_per_point=2, vdw_scale=0.8, step_size=0.25, max_layers=-1, ignore_hs=true, allow_reordering=true))]
#[allow(clippy::too_many_arguments)]
fn rdkit_shape_protrude_dist(
    mol1: &Mol,
    coords1: Vec<[f64; 3]>,
    mol2: &Mol,
    coords2: Vec<[f64; 3]>,
    bits_per_point: u32,
    vdw_scale: f64,
    step_size: f64,
    max_layers: i32,
    ignore_hs: bool,
    allow_reordering: bool,
) -> PyResult<f64> {
    let o = grid_options(
        0.5,
        bits_per_point,
        vdw_scale,
        step_size,
        max_layers,
        ignore_hs,
    );
    chematic_3d::rdkit_shape_protrude_distance(
        &mol1.inner,
        &coords1,
        &mol2.inner,
        &coords2,
        &o,
        allow_reordering,
    )
    .map_err(shape_err)
}

/// RDKit ``rdShapeHelpers.ShapeTverskyIndex(mol1, mol2, alpha, beta)``.
#[pyfunction]
#[pyo3(signature = (mol1, coords1, mol2, coords2, alpha, beta, *, grid_spacing=0.5, bits_per_point=2, vdw_scale=0.8, step_size=0.25, max_layers=-1, ignore_hs=true))]
#[allow(clippy::too_many_arguments)]
fn rdkit_shape_tversky_index(
    mol1: &Mol,
    coords1: Vec<[f64; 3]>,
    mol2: &Mol,
    coords2: Vec<[f64; 3]>,
    alpha: f64,
    beta: f64,
    grid_spacing: f64,
    bits_per_point: u32,
    vdw_scale: f64,
    step_size: f64,
    max_layers: i32,
    ignore_hs: bool,
) -> PyResult<f64> {
    let o = grid_options(
        grid_spacing,
        bits_per_point,
        vdw_scale,
        step_size,
        max_layers,
        ignore_hs,
    );
    chematic_3d::rdkit_shape_tversky_index(
        &mol1.inner,
        &coords1,
        &mol2.inner,
        &coords2,
        alpha,
        beta,
        &o,
    )
    .map_err(shape_err)
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(rdkit_shape_tanimoto_dist, m)?)?;
    m.add_function(wrap_pyfunction!(rdkit_shape_protrude_dist, m)?)?;
    m.add_function(wrap_pyfunction!(rdkit_shape_tversky_index, m)?)?;
    Ok(())
}
