//! Shared Python binding conversions and validation.
use pyo3::exceptions::{PyMemoryError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyByteArray, PyBytes, PyDict, PyInt, PyString};

pub(crate) fn mmff_variant(variant: &str) -> PyResult<chematic_ff::rdkit_mmff::MmffVariant> {
    match variant {
        "MMFF94" => Ok(chematic_ff::rdkit_mmff::MmffVariant::Mmff94),
        "MMFF94s" | "MMFF94S" => Ok(chematic_ff::rdkit_mmff::MmffVariant::Mmff94s),
        _ => Err(PyValueError::new_err(format!(
            "unsupported MMFF variant {variant:?} (expected \"MMFF94\" or \"MMFF94s\")"
        ))),
    }
}

pub(crate) fn element_from_symbol(sym: &str) -> PyResult<chematic_core::Element> {
    chematic_core::Element::from_symbol(sym)
        .ok_or_else(|| PyValueError::new_err(format!("unknown element symbol: {sym:?}")))
}

pub(crate) fn allocation_error<E: std::fmt::Display>(value: E, allocation: bool) -> PyErr {
    if allocation {
        PyMemoryError::new_err(value.to_string())
    } else {
        PyValueError::new_err(value.to_string())
    }
}

pub(crate) fn is_nonbool_int(value: &Bound<'_, PyAny>) -> bool {
    !value.is_instance_of::<PyBool>() && value.is_instance_of::<PyInt>()
}

pub(crate) fn reject_text_bytes(value: &Bound<'_, PyAny>, message: &'static str) -> PyResult<()> {
    if value.is_instance_of::<PyString>()
        || value.is_instance_of::<PyBytes>()
        || value.is_instance_of::<PyByteArray>()
    {
        return Err(PyTypeError::new_err(message));
    }
    Ok(())
}

pub(crate) fn properties_dict<'py, 'a>(
    py: Python<'py>,
    properties: impl IntoIterator<Item = (&'a String, &'a String)>,
) -> Bound<'py, PyDict> {
    let d = PyDict::new(py);
    for (k, v) in properties {
        d.set_item(k, v).ok();
    }
    d
}
