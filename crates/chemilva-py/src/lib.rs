//! The `chemilva._native` extension module.
#![forbid(unsafe_code)]

use pyo3::prelude::*;

mod hs;

#[cfg(feature = "mhlw")]
mod mhlw;

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    #[cfg(feature = "mhlw")]
    mhlw::register(m)?;
    hs::register(m)?;
    chemilva_pybind::register(m)
}
