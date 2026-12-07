//! Many SMARTS patterns compiled once, matched against many molecules.
use std::sync::Arc;

use chematic_smarts::{MatchConfig, SmartsSet, with_perceived_target};
use pyo3::prelude::*;
use rayon::prelude::*;

use crate::Mol;

/// SMARTS patterns compiled once and matched against many molecules
/// (reaction-template applicability, structural alerts).
///
/// ``set.get_matches(mol)`` is exactly
/// ``[i for i, p in enumerate(patterns) if mol.has_substructure(p)]``
/// (matching the molecule's perceived aromaticity, like RDKit
/// ``HasSubstructMatch``), computed with exact feature screens and
/// per-molecule work shared by every pattern.
#[pyclass(name = "SmartsSet", module = "chematic", frozen)]
struct PySmartsSet {
    inner: Arc<SmartsSet>,
}

#[pymethods]
impl PySmartsSet {
    /// Compile ``patterns``; raises ``ValueError`` naming the first pattern
    /// that does not parse.
    #[new]
    #[pyo3(signature = (patterns, use_chirality=false, use_isotopes=true))]
    fn new(patterns: Vec<String>, use_chirality: bool, use_isotopes: bool) -> PyResult<Self> {
        let set = SmartsSet::from_smarts(&patterns)
            .map_err(|e| crate::errors::malformed("smarts", e.to_string()))?
            .with_config(MatchConfig {
                use_chirality,
                use_isotopes,
                ..MatchConfig::default()
            });
        Ok(Self {
            inner: Arc::new(set),
        })
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Ascending indices of the patterns that occur in ``mol``.
    fn get_matches(&self, py: Python<'_>, mol: &Mol) -> Vec<usize> {
        let (set, m) = (&self.inner, &mol.inner);
        py.detach(|| matches(set, m))
    }

    /// Whether any pattern occurs in ``mol``.
    fn has_match(&self, py: Python<'_>, mol: &Mol) -> bool {
        let (set, m) = (&self.inner, &mol.inner);
        py.detach(|| with_perceived_target(m, |t| set.any_match(t)))
    }

    /// Patterns that pass the exact screens for ``mol`` (a superset of
    /// :meth:`get_matches`, computed without searching).
    fn screen(&self, py: Python<'_>, mol: &Mol) -> Vec<usize> {
        let (set, m) = (&self.inner, &mol.inner);
        py.detach(|| with_perceived_target(m, |t| set.candidates(t)))
    }

    /// :meth:`get_matches` for every molecule, in parallel with the GIL
    /// released. ``n_threads=None`` uses all cores.
    #[pyo3(signature = (mols, n_threads=None))]
    fn get_matches_many(
        &self,
        py: Python<'_>,
        mols: Vec<PyRef<'_, Mol>>,
        n_threads: Option<usize>,
    ) -> PyResult<Vec<Vec<usize>>> {
        let targets: Vec<Arc<chematic_core::Molecule>> =
            mols.iter().map(|m| m.inner.clone()).collect();
        let set = &self.inner;
        if matches!(n_threads, Some(0 | 1)) {
            return Ok(py.detach(|| targets.iter().map(|m| matches(set, m)).collect()));
        }
        run_parallel(py, n_threads, || {
            targets.par_iter().map(|m| matches(set, m)).collect()
        })
    }

    /// Parse each SMILES and return its matching pattern indices, in
    /// parallel with the GIL released; ``None`` for a SMILES that does not
    /// parse.
    #[pyo3(signature = (smiles, n_threads=None))]
    fn get_matches_smiles(
        &self,
        py: Python<'_>,
        smiles: Vec<String>,
        n_threads: Option<usize>,
    ) -> PyResult<Vec<Option<Vec<usize>>>> {
        let set = &self.inner;
        if matches!(n_threads, Some(0 | 1)) {
            return Ok(py.detach(|| {
                smiles
                    .iter()
                    .map(|s| chematic_smiles::parse(s).ok().map(|m| matches(set, &m)))
                    .collect()
            }));
        }
        run_parallel(py, n_threads, || {
            smiles
                .par_iter()
                .map(|s| chematic_smiles::parse(s).ok().map(|m| matches(set, &m)))
                .collect()
        })
    }

    fn __repr__(&self) -> String {
        format!("SmartsSet({} patterns)", self.inner.len())
    }
}

fn matches(set: &SmartsSet, mol: &chematic_core::Molecule) -> Vec<usize> {
    with_perceived_target(mol, |t| set.matching_indices(t))
}

pub(crate) fn run_parallel<T: Send>(
    py: Python<'_>,
    n_threads: Option<usize>,
    work: impl FnOnce() -> T + Send,
) -> PyResult<T> {
    match n_threads {
        None => Ok(py.detach(work)),
        Some(n) => {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(n.max(1))
                .build()
                .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?;
            Ok(py.detach(|| pool.install(work)))
        }
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySmartsSet>()
}
