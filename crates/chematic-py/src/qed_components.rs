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

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(
        m,
        _qed_properties,
        _qed_desirabilities,
        _qed_from_properties,
        _qed_weighted
    )
}
