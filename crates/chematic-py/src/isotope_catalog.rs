//! Nuclide mass and abundance lookup for Python.
use chematic_core::{Element, atomic_weight};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Return `(mass_number, mass_da, natural_abundance)` for an atomic number.
///
/// Abundance is a fraction or None when no positive value is reported. None
/// does not imply instability. This catalogue does not include half-lives.
#[pyfunction]
pub fn isotope_catalog(atomic_number: u8) -> PyResult<Vec<(u16, f64, Option<f64>)>> {
    let element = Element::from_atomic_number(atomic_number)
        .ok_or_else(|| PyValueError::new_err("atomic_number must be between 1 and 118"))?;
    Ok(atomic_weight::isotopes(element)
        .map(|i| (i.mass_number, i.mass_da, i.natural_abundance))
        .collect())
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(isotope_catalog, module)?)
}
