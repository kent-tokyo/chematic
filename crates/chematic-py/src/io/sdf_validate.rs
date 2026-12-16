//! `chematic.validate_sdf`: stream every record of an SDF file with its
//! status, issues and exact source text.

use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict, PyList};

use chematic_mol::sdf_validate::{
    SdfIssue, SdfValidateOptions, SdfValidationSummary, SdfValidator, ValidatedSdfRecord,
};

type Input = chematic_mol::SdfInput<std::fs::File>;

/// One validated SDF record.
#[pyclass(name = "ValidatedSdfRecord", frozen)]
pub(super) struct PyValidatedSdfRecord {
    inner: ValidatedSdfRecord,
    record: Option<Py<super::PySdfRecord>>,
}

fn issue_dict<'py>(py: Python<'py>, issue: &SdfIssue) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("severity", issue.severity.as_str())?;
    d.set_item("code", issue.code)?;
    d.set_item("detail", issue.detail)?;
    d.set_item("message", &issue.message)?;
    d.set_item("line", issue.line)?;
    d.set_item("atoms", &issue.atoms)?;
    d.set_item("bonds", &issue.bonds)?;
    Ok(d)
}

fn summary_dict<'py>(py: Python<'py>, s: &SdfValidationSummary) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("records", s.records)?;
    d.set_item("accepted", s.accepted + s.accepted_with_warnings)?;
    d.set_item("accepted_with_warnings", s.accepted_with_warnings)?;
    d.set_item("rejected", s.rejected)?;
    d.set_item("rejected_by_code", s.rejected_by_code.clone())?;
    d.set_item("warnings_by_code", s.warnings_by_code.clone())?;
    d.set_item("bytes", s.bytes)?;
    Ok(d)
}

#[pymethods]
impl PyValidatedSdfRecord {
    /// 0-based record index in the file.
    #[getter]
    fn index(&self) -> usize {
        self.inner.index
    }
    /// 1-based line number of the record's first line.
    #[getter]
    fn line(&self) -> usize {
        self.inner.first_line
    }
    /// Byte offset of the record in the (decompressed) input.
    #[getter]
    fn byte_offset(&self) -> u64 {
        self.inner.byte_offset
    }
    /// Exact source bytes; concatenating every record's ``raw`` gives the input back.
    #[getter]
    fn raw<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.inner.raw)
    }
    /// Title line (may be empty).
    #[getter]
    fn name(&self) -> &str {
        &self.inner.name
    }
    /// ``"accepted"``, ``"accepted_with_warnings"`` or ``"rejected"``.
    #[getter]
    fn status(&self) -> &'static str {
        self.inner.status.as_str()
    }
    /// True unless the record was rejected.
    #[getter]
    fn accepted(&self) -> bool {
        self.inner.status.is_accepted()
    }
    /// Issues as dicts with ``severity``, ``code``, ``detail``, ``message``, ``line``, ``atoms``, ``bonds``.
    #[getter]
    fn issues<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let list = PyList::empty(py);
        for issue in &self.inner.issues {
            list.append(issue_dict(py, issue)?)?;
        }
        Ok(list)
    }
    /// Parsed record when ``keep_records=True`` and the record parsed.
    #[getter]
    fn record(&self, py: Python<'_>) -> Option<Py<super::PySdfRecord>> {
        self.record.as_ref().map(|r| r.clone_ref(py))
    }
    fn __repr__(&self) -> String {
        let codes: Vec<&str> = self.inner.issues.iter().map(|i| i.code).collect();
        format!(
            "ValidatedSdfRecord(index={}, line={}, status='{}', issues={codes:?})",
            self.inner.index,
            self.inner.first_line,
            self.inner.status.as_str()
        )
    }
}

/// Iterator returned by :func:`validate_sdf`.
#[pyclass(name = "SdfValidator", unsendable)]
pub(super) struct PySdfValidator {
    inner: SdfValidator<Input>,
    summary: SdfValidationSummary,
}

#[pymethods]
impl PySdfValidator {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<PyValidatedSdfRecord>> {
        let Some(mut record) = self.inner.next() else {
            if let Some(error) = self.inner.io_error() {
                return Err(pyo3::exceptions::PyIOError::new_err(error.to_string()));
            }
            return Ok(None);
        };
        self.summary.add(&record);
        let parsed = match record.record.take() {
            Some(rec) => Some(Py::new(py, super::py_sdf_record(rec))?),
            None => None,
        };
        Ok(Some(PyValidatedSdfRecord {
            inner: record,
            record: parsed,
        }))
    }

    /// Counts so far: ``records``, ``accepted``, ``accepted_with_warnings``,
    /// ``rejected``, ``rejected_by_code``, ``warnings_by_code``, ``bytes``.
    #[getter]
    fn summary<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        summary_dict(py, &self.summary)
    }
}

/// Validate every record of an SDF file, streaming.
///
/// Each record is yielded with its status, issue codes (``malformed_record``,
/// ``invalid_valence``, ``kekulization_failure``, ...), line number, byte
/// offset and exact source bytes, so accepted and rejected records can be
/// written to separate files without reparsing. A bad record never stops the
/// iteration. ``chemistry=False`` only checks that records parse.
#[pyfunction]
#[pyo3(signature = (path, *, compression="auto", chemistry=true, max_record_bytes=None, keep_records=false))]
pub(super) fn validate_sdf(
    #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
    compression: &str,
    chemistry: bool,
    max_record_bytes: Option<usize>,
    keep_records: bool,
) -> PyResult<PySdfValidator> {
    let compression = match compression {
        "plain" => chematic_mol::SdfCompression::Plain,
        "gzip" => chematic_mol::SdfCompression::Gzip,
        "auto" => chematic_mol::SdfCompression::Auto,
        _ => {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "compression must be plain, gzip or auto",
            ));
        }
    };
    let mut options = SdfValidateOptions {
        chemistry,
        keep_records,
        ..SdfValidateOptions::default()
    };
    if let Some(limit) = max_record_bytes {
        if limit == 0 {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "max_record_bytes must be greater than zero",
            ));
        }
        options.max_record_bytes = limit;
    }
    let file = std::fs::File::open(&path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("{}: {e}", path.display())))?;
    let input = chematic_mol::SdfInput::new(file, compression)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    Ok(PySdfValidator {
        inner: SdfValidator::new(input, options),
        summary: SdfValidationSummary::default(),
    })
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyValidatedSdfRecord>()?;
    m.add_class::<PySdfValidator>()?;
    m.add_function(wrap_pyfunction!(validate_sdf, m)?)?;
    Ok(())
}
