//! Python wrappers for bounded periodic atom-set searches.
use chematic_trajectory::periodic_contacts::{
    self, ContactOptions, PeriodicContact, PeriodicContactsError,
};
use pyo3::{exceptions::PyValueError, prelude::*};

type Contact = (usize, usize, f64, [f64; 3]);
fn tuple(value: PeriodicContact) -> Contact {
    (
        value.source,
        value.target,
        value.distance,
        value.displacement,
    )
}
fn error(value: PeriodicContactsError) -> PyErr {
    PyValueError::new_err(format!("periodic spatial search: {value:?}"))
}

/// Directed contacts under fully periodic boundaries, using the nearest image.
/// Coordinates and cell rows are in Å. Atom indices can come from SMARTS.
/// Pairs are sorted; no more than one periodic image per atom pair is returned.
#[pyfunction]
#[pyo3(signature = (positions, references, targets, cell, cutoff, *, include_self=false,
                    max_pair_checks=100_000, max_contacts=100_000))]
#[allow(clippy::too_many_arguments)]
fn periodic_spatial_contacts(
    positions: Vec<[f64; 3]>,
    references: Vec<usize>,
    targets: Vec<usize>,
    cell: [[f64; 3]; 3],
    cutoff: f64,
    include_self: bool,
    max_pair_checks: usize,
    max_contacts: usize,
) -> PyResult<Vec<Contact>> {
    periodic_contacts::contacts_within(
        cell,
        &positions,
        &references,
        &targets,
        ContactOptions {
            cutoff,
            include_self,
            max_pair_checks,
            max_contacts,
        },
    )
    .map(|items| items.into_iter().map(tuple).collect())
    .map_err(error)
}

/// Nearest target per reference under fully periodic boundaries, or None.
/// Ties choose the lower target index; output follows reference order.
#[pyfunction]
#[pyo3(signature = (positions, references, targets, cell, *, include_self=false, max_pair_checks=100_000))]
fn periodic_spatial_nearest(
    positions: Vec<[f64; 3]>,
    references: Vec<usize>,
    targets: Vec<usize>,
    cell: [[f64; 3]; 3],
    include_self: bool,
    max_pair_checks: usize,
) -> PyResult<Vec<Option<Contact>>> {
    periodic_contacts::nearest_neighbors(
        cell,
        &positions,
        &references,
        &targets,
        include_self,
        max_pair_checks,
    )
    .map(|items| items.into_iter().map(|item| item.map(tuple)).collect())
    .map_err(error)
}

pub fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(periodic_spatial_contacts, module)?)?;
    module.add_function(wrap_pyfunction!(periodic_spatial_nearest, module)?)?;
    Ok(())
}
