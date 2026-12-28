//! The `chemilva._native` extension module.
#![forbid(unsafe_code)]

use pyo3::prelude::*;

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    chemilva_pybind::register(m)
}
