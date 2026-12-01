use super::*;

/// Read an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
#[pyfunction]
pub(super) fn parse_mdff<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let record = chematic_mol::parse_mdff(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Write an MDFF POSFF/CONTFF geometry record without a companion IONS.POT file.
#[pyfunction]
pub(super) fn write_mdff(py: Python<'_>, record: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let record: chematic_mol::MdffRecord =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_mdff(&record).map_err(PyValueError::new_err)
}

/// Read a geometry and optional IONS.POT companion.
#[pyfunction]
#[pyo3(signature = (text, ions=None))]
pub(super) fn parse_mdff_with_ions<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
    ions: Option<&Bound<'_, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let ions = ions
        .map(super::serialized_input::serialized_text)
        .transpose()?;
    let record = chematic_mol::parse_mdff_with_ions(text, ions).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Write a geometry and its optional IONS.POT companion.
#[pyfunction]
pub(super) fn write_mdff_with_ions(
    py: Python<'_>,
    record: &Bound<'_, PyDict>,
) -> PyResult<(String, Option<String>)> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let record: chematic_mol::MdffRecord =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_mdff_with_ions(&record).map_err(PyValueError::new_err)
}

/// Read MDFF with opaque type labels and optional IONS.POT.
#[pyfunction]
#[pyo3(signature = (text, ions=None))]
pub(super) fn parse_mdff_labeled_with_ions<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
    ions: Option<&Bound<'_, PyAny>>,
) -> PyResult<Bound<'py, PyAny>> {
    let ions = ions
        .map(super::serialized_input::serialized_text)
        .transpose()?;
    let record =
        chematic_mol::parse_mdff_labeled_with_ions(text, ions).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&record).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Write opaque MDFF type labels and an optional IONS.POT companion.
#[pyfunction]
pub(super) fn write_mdff_labeled_with_ions(
    py: Python<'_>,
    record: &Bound<'_, PyDict>,
) -> PyResult<(String, Option<String>)> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (record,), Some(&kwargs))?
        .extract()?;
    let record: chematic_mol::MdffLabeledRecord =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_mdff_labeled_with_ions(&record).map_err(PyValueError::new_err)
}
