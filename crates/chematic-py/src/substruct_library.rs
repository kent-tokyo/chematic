//! Screened substructure search over a molecule collection and
//! tautomer-insensitive molecule queries.
use chematic_chem::substruct_library::{SubstructLibrary, TautomerQuery};
use pyo3::exceptions::PyIndexError;
use pyo3::prelude::*;

use crate::Mol;
use crate::substruct_edit::Query;

/// ``rdSubstructLibrary.SubstructLibrary`` with pattern-fingerprint screening.
///
/// Molecule queries are screened with the RDKit Pattern fingerprint and then
/// matched with molecule-query semantics; SMARTS queries are matched without
/// the fingerprint screen. Results are ascending molecule indices.
#[pyclass(name = "SubstructLibrary", module = "chematic")]
struct PySubstructLibrary {
    inner: SubstructLibrary,
}

#[pymethods]
impl PySubstructLibrary {
    #[new]
    #[pyo3(signature = (molecules=None))]
    fn new(molecules: Option<Vec<PyRef<'_, Mol>>>) -> Self {
        let inner = molecules
            .unwrap_or_default()
            .iter()
            .map(|m| (*m.inner).clone())
            .collect();
        Self { inner }
    }

    /// Build a library from SMILES strings; raises ``ValueError`` on the first invalid one.
    #[staticmethod]
    fn from_smiles(smiles: Vec<String>) -> PyResult<Self> {
        let mut inner = SubstructLibrary::new();
        for s in &smiles {
            let mol = chematic_smiles::parse(s)
                .map_err(|e| crate::errors::malformed("smiles", e.to_string()))?;
            inner.add(mol);
        }
        Ok(Self { inner })
    }

    /// Add a molecule; returns its index.
    fn add_mol(&mut self, mol: &Mol) -> usize {
        self.inner.add((*mol.inner).clone())
    }

    /// Molecule ``index`` as a new :class:`Mol`.
    fn get_mol(&self, index: usize) -> PyResult<Mol> {
        self.inner
            .molecule(index)
            .map(|m| Mol::bare(m.clone()))
            .ok_or_else(|| PyIndexError::new_err("molecule index out of range"))
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Indices of molecules containing ``query`` (SMARTS text or :class:`Mol`).
    /// With ``use_chirality=True`` stereo must also agree (RDKit
    /// ``useChirality``).
    #[pyo3(signature = (query, max_results=None, use_chirality=false))]
    fn get_matches(
        &self,
        py: Python<'_>,
        query: &Bound<'_, PyAny>,
        max_results: Option<usize>,
        use_chirality: bool,
    ) -> PyResult<Vec<usize>> {
        let query = Query::extract(query)?;
        let lib = &self.inner;
        Ok(py.detach(|| lib.get_matches_with_chirality(query.view(), max_results, use_chirality)))
    }

    /// Number of molecules containing ``query``.
    #[pyo3(signature = (query, use_chirality=false))]
    fn count_matches(
        &self,
        py: Python<'_>,
        query: &Bound<'_, PyAny>,
        use_chirality: bool,
    ) -> PyResult<usize> {
        let query = Query::extract(query)?;
        let lib = &self.inner;
        Ok(py.detach(|| {
            lib.get_matches_with_chirality(query.view(), None, use_chirality)
                .len()
        }))
    }

    /// Whether any molecule contains ``query``.
    #[pyo3(signature = (query, use_chirality=false))]
    fn has_match(&self, query: &Bound<'_, PyAny>, use_chirality: bool) -> PyResult<bool> {
        let query = Query::extract(query)?;
        Ok(!self
            .inner
            .get_matches_with_chirality(query.view(), Some(1), use_chirality)
            .is_empty())
    }

    fn __repr__(&self) -> String {
        format!("SubstructLibrary({} molecules)", self.inner.len())
    }
}

/// ``rdTautomerQuery.TautomerQuery``: matches a target when any tautomer of
/// the query matches it (molecule-query semantics). Tautomers come from
/// chematic's native enumerator and keep the query's atom order.
#[pyclass(name = "TautomerQuery", module = "chematic")]
struct PyTautomerQuery {
    inner: TautomerQuery,
}

#[pymethods]
impl PyTautomerQuery {
    #[new]
    fn new(query: &Mol) -> Self {
        Self {
            inner: TautomerQuery::new(&query.inner),
        }
    }

    /// The query tautomers (the input first).
    fn tautomers(&self) -> Vec<Mol> {
        self.inner
            .tautomers()
            .iter()
            .map(|m| Mol::bare(m.clone()))
            .collect()
    }

    /// Unique matches of any tautomer in ``target``, in query-atom order.
    /// With ``use_chirality=True`` stereo on atoms and bonds that are the
    /// same in every tautomer must also agree (RDKit ``useChirality``);
    /// stereo on tautomerically labile atoms and bonds is ignored.
    #[pyo3(signature = (target, max_matches=1000, use_chirality=false))]
    fn substruct_matches(
        &self,
        target: &Mol,
        max_matches: usize,
        use_chirality: bool,
    ) -> Vec<Vec<usize>> {
        self.inner
            .substruct_matches_with_chirality(&target.inner, max_matches, use_chirality)
    }

    /// Whether any tautomer of the query occurs in ``target``.
    #[pyo3(signature = (target, use_chirality=false))]
    fn is_substruct_of(&self, target: &Mol, use_chirality: bool) -> bool {
        self.inner
            .is_substruct_of_with_chirality(&target.inner, use_chirality)
    }

    fn __repr__(&self) -> String {
        format!("TautomerQuery({} tautomers)", self.inner.tautomers().len())
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySubstructLibrary>()?;
    m.add_class::<PyTautomerQuery>()
}
