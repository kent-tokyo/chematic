//! Python wrapper for SMARTS mismatch explanations.

use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Why a SMARTS query does or does not match a molecule.
///
/// Returned by :meth:`Mol.explain_substructure`. ``status`` is one of
/// ``"matched"``, ``"explained"``, ``"unexplained"``, ``"unsupported"`` or
/// ``"limit_exceeded"``. ``summary`` is a readable report; :meth:`to_dict`
/// and :meth:`to_json` give the full structure (per-atom term census,
/// causes with the dropped conditions, observed target values, verified
/// alternative SMARTS and nested explanations of recursive SMARTS). The
/// JSON is the same document the CLI and the WASM build return.
#[pyclass(
    name = "SubstructureExplanation",
    module = "chematic",
    frozen,
    skip_from_py_object
)]
pub struct PySubstructureExplanation {
    pub(crate) inner: chematic_smarts::SubstructureExplanation,
}

#[pymethods]
impl PySubstructureExplanation {
    /// ``"matched"``, ``"explained"``, ``"unexplained"``, ``"unsupported"`` or ``"limit_exceeded"``.
    #[getter]
    fn status(&self) -> &'static str {
        self.inner.status.as_str()
    }

    /// ``True`` when the query matches as written.
    #[getter]
    fn matched(&self) -> bool {
        self.inner.status == chematic_smarts::ExplainStatus::Matched
    }

    /// Multi-line readable report.
    #[getter]
    fn summary(&self) -> String {
        self.inner.summary()
    }

    /// Why the search stopped early (``"attempts"``, ``"visit_budget"``) or ``None``.
    #[getter]
    fn limit(&self) -> Option<&'static str> {
        self.inner.limit.map(chematic_smarts::LimitReason::as_str)
    }

    /// Number of searches run.
    #[getter]
    fn attempts(&self) -> usize {
        self.inner.attempts
    }

    /// Embeddings when the query matches (query-atom order).
    #[getter]
    fn matches(&self) -> Vec<Vec<usize>> {
        self.inner.matches.clone()
    }

    /// Target atoms where a dropped condition failed (first cause).
    #[getter]
    fn failed_atoms(&self) -> Vec<usize> {
        self.inner.highlight().failed_atoms
    }

    /// Target bonds where a dropped condition failed (first cause).
    #[getter]
    fn failed_bonds(&self) -> Vec<usize> {
        self.inner.highlight().failed_bonds
    }

    /// The report as a JSON string.
    fn to_json(&self) -> String {
        self.inner.to_json()
    }

    /// The report as a dict (``json.loads(self.to_json())``).
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let json = py.import("json")?;
        json.call_method1("loads", (self.inner.to_json(),))?
            .cast_into::<PyDict>()
            .map_err(Into::into)
    }

    /// The causes, as dicts (see :meth:`to_dict`).
    #[getter]
    fn causes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.to_dict(py)?.as_any().get_item("causes")
    }

    fn __str__(&self) -> String {
        self.inner.summary()
    }

    fn __repr__(&self) -> String {
        format!(
            "SubstructureExplanation(status={:?}, causes={})",
            self.inner.status.as_str(),
            self.inner.causes.len()
        )
    }
}

pub(crate) fn explain_config(
    use_chirality: bool,
    max_relaxed_conditions: usize,
    max_attempts: usize,
    visit_budget: u64,
) -> chematic_smarts::ExplainConfig {
    chematic_smarts::ExplainConfig {
        match_config: chematic_smarts::MatchConfig {
            use_chirality,
            ..Default::default()
        },
        max_relaxed_conditions,
        max_attempts,
        attempt_visit_budget: visit_budget,
        ..Default::default()
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySubstructureExplanation>()
}
