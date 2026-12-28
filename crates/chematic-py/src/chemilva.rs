//! Bindings for the Chemilva functions behind `chematic.sds`, `.ghs` and
//! `.regulatory`. The `chemilva` package has its own copy.

use pyo3::prelude::*;

mod ghs;
mod mixture;
mod regulatory;
mod sds;

/// Add `_sds_*`, `_Ghs*`, `_Regulatory*` and `_mixture_*` to a module.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    regulatory::register(m)?;
    ghs::register(m)?;
    sds::register(m)?;
    mixture::register(m)
}
