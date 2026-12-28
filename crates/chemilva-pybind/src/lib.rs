//! PyO3 bindings for the Chemilva functions, registered into both the `chemilva`
//! and the `chematic` extension modules so there is one implementation.
#![forbid(unsafe_code)]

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
