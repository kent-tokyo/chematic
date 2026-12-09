//! QED components (`rdkit.Chem.QED.properties`, `ads`, weighted `qed`).
//! Python wrappers live in `chematic/_qed.py`.

use pyo3::prelude::*;

use crate::Mol;

/// `QED.properties(mol)` as 8 floats (MW, ALOGP, HBA, HBD, PSA, ROTB, AROM, ALERTS).
#[pyfunction]
fn _qed_properties(mol: &Mol) -> [f64; 8] {
    chematic_chem::qed_properties(&mol.inner).to_array()
}

/// The eight ADS desirabilities of precomputed properties.
#[pyfunction]
fn _qed_desirabilities(properties: [f64; 8]) -> [f64; 8] {
    chematic_chem::qed_desirabilities(&chematic_chem::QedProperties::from_array(properties))
}

/// QED of precomputed properties with the given weights.
#[pyfunction]
fn _qed_from_properties(properties: [f64; 8], weights: [f64; 8]) -> f64 {
    chematic_chem::qed_from_properties(
        &chematic_chem::QedProperties::from_array(properties),
        &weights,
    )
}

/// QED of `mol` with the given weights.
#[pyfunction]
fn _qed_weighted(mol: &Mol, weights: [f64; 8]) -> f64 {
    chematic_chem::qed_weighted(&mol.inner, &weights)
}

/// Exact integer characteristic-polynomial coefficients behind Ipc,
/// leading coefficient first; ``None`` above 1000 atoms or past 128 bits.
#[pyfunction]
fn ipc_exact_coefficients(mol: &Mol) -> Option<Vec<i128>> {
    chematic_chem::ipc_exact_coefficients(&mol.inner)
}

/// ``(Ipc, AvgIpc)`` from the exact integer characteristic polynomial;
/// ``None`` where :func:`ipc_exact_coefficients` is.
#[pyfunction]
fn ipc_exact(mol: &Mol) -> Option<(f64, f64)> {
    chematic_chem::ipc_exact(&mol.inner)
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(
        m,
        _qed_properties,
        _qed_desirabilities,
        _qed_from_properties,
        _qed_weighted,
        ipc_exact_coefficients,
        ipc_exact
    )
}
