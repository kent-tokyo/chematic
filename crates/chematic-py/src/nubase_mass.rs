use chematic_core::Element;
use chematic_nuclear_data::evaluated_mass;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Look up an evaluated NUBASE2020 ground-state mass and its source uncertainty.
#[pyfunction]
fn evaluated_nuclide_mass(
    py: Python<'_>,
    atomic_number: i64,
    mass_number: i64,
) -> PyResult<Option<Bound<'_, PyDict>>> {
    let element = u8::try_from(atomic_number)
        .ok()
        .and_then(Element::from_atomic_number)
        .ok_or_else(|| PyValueError::new_err("atomic_number must be between 1 and 118"))?;
    let a = u16::try_from(mass_number)
        .ok()
        .filter(|&value| value > 0)
        .ok_or_else(|| PyValueError::new_err("mass_number must be between 1 and 65535"))?;
    let Some(mass) = evaluated_mass(element, a) else {
        return Ok(None);
    };
    let row = PyDict::new(py);
    row.set_item("mass_number", mass.mass_number)?;
    row.set_item("mass_excess_kev", mass.mass_excess_kev)?;
    row.set_item("uncertainty_kev", mass.uncertainty_kev)?;
    row.set_item("mass_estimated", mass.mass_estimated)?;
    row.set_item("uncertainty_estimated", mass.uncertainty_estimated)?;
    row.set_item("atomic_mass_u", mass.atomic_mass_u())?;
    row.set_item("uncertainty_u", mass.uncertainty_u())?;
    Ok(Some(row))
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(evaluated_nuclide_mass, module)?)
}
