use chematic_core::Element;
use chematic_nuclear_data::{LifetimeKind, nuclides};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Return the union of RDKit isotope masses and NUBASE2020 lifetimes.
/// Absent fields are None. Lifetime values retain source units and qualifiers.
#[pyfunction]
fn nuclide_info(py: Python<'_>, atomic_number: u8) -> PyResult<Vec<Bound<'_, PyDict>>> {
    let element = Element::from_atomic_number(atomic_number)
        .ok_or_else(|| PyValueError::new_err("atomic_number must be between 1 and 118"))?;
    nuclides(element)
        .into_iter()
        .map(|record| {
            let row = PyDict::new(py);
            row.set_item("mass_number", record.mass_number)?;
            row.set_item("mass_da", record.mass_da)?;
            row.set_item("natural_abundance", record.natural_abundance)?;
            let lifetime = match record.lifetime {
                None => None,
                Some(life) => {
                    let value = PyDict::new(py);
                    value.set_item(
                        "kind",
                        match life.kind {
                            LifetimeKind::Stable => "stable",
                            LifetimeKind::ParticleUnstable => "particle_unstable",
                            LifetimeKind::Reported => "reported",
                            LifetimeKind::Unknown => "unknown",
                        },
                    )?;
                    value.set_item("value", life.value)?;
                    value.set_item("unit", life.unit)?;
                    value.set_item("uncertainty", life.uncertainty)?;
                    Some(value)
                }
            };
            row.set_item("lifetime", lifetime)?;
            Ok(row)
        })
        .collect()
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(nuclide_info, module)?)
}
