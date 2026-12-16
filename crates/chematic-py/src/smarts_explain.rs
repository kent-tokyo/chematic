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

/// Whether a chiral SMARTS matches the stereoisomers a molecule with
/// unassigned stereo stands for.
///
/// Returned by :meth:`Mol.stereo_determination`. ``determination`` is
/// ``"all_match"``, ``"some_match"``, ``"none_match"`` or ``"undetermined"``
/// (``reason`` says why). For ``"some_match"``, ``matching_example`` and
/// ``non_matching_example`` are RDKit SMILES of one isomer each,
/// ``non_matching_explanation`` says why the query misses the second and
/// ``deciding_atoms`` are the input atoms where it puts the blocking stereo.
#[pyclass(
    name = "StereoDeterminationReport",
    module = "chematic",
    frozen,
    skip_from_py_object
)]
pub struct PyStereoDeterminationReport {
    pub(crate) inner: chematic_chem::smarts_stereo::StereoDeterminationReport,
}

#[pymethods]
impl PyStereoDeterminationReport {
    /// ``"all_match"``, ``"some_match"``, ``"none_match"`` or ``"undetermined"``.
    #[getter]
    fn determination(&self) -> &'static str {
        self.inner.determination.as_str()
    }

    /// Unassigned stereo elements RDKit flips, or ``None``.
    #[getter]
    fn unassigned(&self) -> Option<u32> {
        self.inner.unassigned
    }

    /// Stereoisomers checked.
    #[getter]
    fn isomers(&self) -> usize {
        self.inner.isomers
    }

    /// Stereoisomers that match.
    #[getter]
    fn matching(&self) -> usize {
        self.inner.matching
    }

    /// A matching stereoisomer (RDKit SMILES) or ``None``.
    #[getter]
    fn matching_example(&self) -> Option<String> {
        self.inner.matching_example.clone()
    }

    /// A non-matching stereoisomer (RDKit SMILES) or ``None``.
    #[getter]
    fn non_matching_example(&self) -> Option<String> {
        self.inner.non_matching_example.clone()
    }

    /// Why the query misses ``non_matching_example`` (``"some_match"`` only).
    #[getter]
    fn non_matching_explanation(&self) -> Option<PySubstructureExplanation> {
        self.inner
            .non_matching_explanation
            .clone()
            .map(|inner| PySubstructureExplanation { inner })
    }

    /// Input atoms whose stereo decides the answer.
    #[getter]
    fn deciding_atoms(&self) -> Vec<usize> {
        self.inner.deciding_atoms.clone()
    }

    /// Why the result is ``"undetermined"``, or ``None``.
    #[getter]
    fn reason(&self) -> Option<String> {
        self.inner.reason.clone()
    }

    /// Readable report.
    #[getter]
    fn summary(&self) -> String {
        self.inner.summary()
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

    fn __str__(&self) -> String {
        self.inner.summary()
    }

    fn __repr__(&self) -> String {
        format!(
            "StereoDeterminationReport(determination={:?}, matching={}/{})",
            self.inner.determination.as_str(),
            self.inner.matching,
            self.inner.isomers
        )
    }
}

/// Which molecules a SMARTS rewrite gains and loses.
///
/// Returned by :func:`compare_smarts_rewrite`. ``gained`` and ``lost`` are
/// the indices of the molecules only the new / only the old query matches;
/// ``gained_examples`` and ``lost_examples`` hold the smallest of them
/// (fewest heavy atoms) as dicts with ``index``, ``heavy_atoms`` and the two
/// :class:`SubstructureExplanation` reports ``old`` and ``new``. The JSON
/// is the same document ``chematic smarts-diff --json`` prints (without the
/// CLI's ``input``, ``unreadable`` and ``titles``).
#[pyclass(
    name = "SmartsRewriteReport",
    module = "chematic",
    frozen,
    skip_from_py_object
)]
pub struct PySmartsRewriteReport {
    inner: chematic_smarts::SmartsRewriteReport,
}

fn examples<'py>(
    py: Python<'py>,
    examples: &[chematic_smarts::RewriteExample],
) -> PyResult<Vec<Bound<'py, PyDict>>> {
    examples
        .iter()
        .map(|e| {
            let d = PyDict::new(py);
            d.set_item("index", e.index)?;
            d.set_item("heavy_atoms", e.heavy_atoms)?;
            d.set_item(
                "old",
                PySubstructureExplanation {
                    inner: e.old.clone(),
                },
            )?;
            d.set_item(
                "new",
                PySubstructureExplanation {
                    inner: e.new.clone(),
                },
            )?;
            Ok(d)
        })
        .collect()
}

#[pymethods]
impl PySmartsRewriteReport {
    /// Molecules compared.
    #[getter]
    fn molecules(&self) -> usize {
        self.inner.molecules
    }

    /// Molecules both queries match.
    #[getter]
    fn both(&self) -> usize {
        self.inner.both
    }

    /// Molecules neither query matches.
    #[getter]
    fn neither(&self) -> usize {
        self.inner.neither
    }

    /// Indices of the molecules only the new query matches.
    #[getter]
    fn gained(&self) -> Vec<usize> {
        self.inner.gained.clone()
    }

    /// Indices of the molecules only the old query matches.
    #[getter]
    fn lost(&self) -> Vec<usize> {
        self.inner.lost.clone()
    }

    /// ``True`` when the two queries agree on every molecule compared.
    #[getter]
    fn same(&self) -> bool {
        self.inner.same()
    }

    /// Smallest newly matched molecules, explained.
    #[getter]
    fn gained_examples<'py>(&self, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        examples(py, &self.inner.gained_examples)
    }

    /// Smallest molecules no longer matched, explained.
    #[getter]
    fn lost_examples<'py>(&self, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        examples(py, &self.inner.lost_examples)
    }

    /// Multi-line readable report.
    #[getter]
    fn summary(&self) -> String {
        self.inner.summary()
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

    fn __str__(&self) -> String {
        self.inner.summary()
    }

    fn __repr__(&self) -> String {
        format!(
            "SmartsRewriteReport(molecules={}, gained={}, lost={})",
            self.inner.molecules,
            self.inner.gained.len(),
            self.inner.lost.len()
        )
    }
}

/// Compare two SMARTS on a set of molecules: which molecules the rewrite
/// gains (only ``new`` matches) and loses (only ``old`` matches), with the
/// smallest ``examples`` of each explained by :meth:`Mol.explain_substructure`.
///
/// Matching is that of :meth:`Mol.has_substructure`::
///
///     mols = [chematic.from_smiles(s) for s in ["CCO", "Oc1ccccc1", "CC(=O)O"]]
///     report = chematic.compare_smarts_rewrite("[OX2H]", "[OX2H][CX4]", mols)
///     report.lost                         # [1, 2]
///     print(report.lost_examples[0]["new"].summary)
///
/// Raises ``ValueError`` for invalid SMARTS.
#[pyfunction]
#[pyo3(signature = (old, new, mols, use_chirality = false, *, examples = 1, max_relaxed_conditions = 3, max_attempts = 4096, visit_budget = 1_000_000))]
#[allow(clippy::too_many_arguments)]
fn compare_smarts_rewrite(
    py: Python<'_>,
    old: &str,
    new: &str,
    mols: Vec<PyRef<'_, crate::Mol>>,
    use_chirality: bool,
    examples: usize,
    max_relaxed_conditions: usize,
    max_attempts: usize,
    visit_budget: u64,
) -> PyResult<PySmartsRewriteReport> {
    let config = chematic_smarts::RewriteConfig {
        explain: explain_config(
            use_chirality,
            max_relaxed_conditions,
            max_attempts,
            visit_budget,
        ),
        max_examples: examples,
    };
    let mut scan = chematic_smarts::SmartsRewrite::new(old, new, config).map_err(|e| {
        crate::errors::malformed("smarts", format!("invalid SMARTS '{old}' or '{new}': {e}"))
    })?;
    let targets: Vec<std::sync::Arc<chematic_core::Molecule>> =
        mols.iter().map(|m| m.inner.clone()).collect();
    let inner = py.detach(|| {
        for (index, mol) in targets.iter().enumerate() {
            scan.add(index, mol);
        }
        scan.finish()
    });
    Ok(PySmartsRewriteReport { inner })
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
    m.add_class::<PySubstructureExplanation>()?;
    m.add_class::<PySmartsRewriteReport>()?;
    m.add_class::<PyStereoDeterminationReport>()?;
    m.add_function(wrap_pyfunction!(compare_smarts_rewrite, m)?)
}
