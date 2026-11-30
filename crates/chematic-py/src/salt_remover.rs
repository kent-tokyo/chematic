//! RDKit ``SaltRemover`` with per-salt removed-fragment counts.
use chematic_chem::salt_remover::{DeletedSalt, SaltRemover};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::Mol;

/// ``rdkit.Chem.SaltRemover.SaltRemover``: strip whole fragments that match
/// salt SMARTS patterns, applied in definition order.
///
/// ``defn_data`` uses RDKit's ``Salts.txt`` format (one SMARTS per line,
/// ``//`` comments, text after whitespace is a label); ``None`` uses RDKit's
/// default list. The stripped molecule is not re-sanitized.
#[pyclass(name = "SaltRemover", module = "chematic")]
struct PySaltRemover {
    inner: SaltRemover,
}

fn deleted_to_py<'py>(py: Python<'py>, d: &DeletedSalt) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("smarts", &d.smarts)?;
    dict.set_item("label", &d.label)?;
    dict.set_item("count", d.count)?;
    let frags: Vec<(String, usize)> = d
        .fragments
        .iter()
        .map(|f| (f.smiles.clone(), f.count))
        .collect();
    dict.set_item("fragments", frags)?;
    Ok(dict)
}

#[pymethods]
impl PySaltRemover {
    #[new]
    #[pyo3(signature = (defn_data=None, use_chirality=false))]
    fn new(defn_data: Option<&str>, use_chirality: bool) -> PyResult<Self> {
        let inner = match defn_data {
            None => SaltRemover::rdkit_default(),
            Some(text) => SaltRemover::from_definitions(text)
                .map_err(|e| PyValueError::new_err(e.to_string()))?,
        };
        Ok(Self {
            inner: inner.with_chirality(use_chirality),
        })
    }

    /// Salt patterns as ``(smarts, label)`` pairs, in application order.
    #[getter]
    fn salts(&self) -> Vec<(String, String)> {
        self.inner
            .salts()
            .iter()
            .map(|s| (s.smarts.clone(), s.label.clone()))
            .collect()
    }

    /// ``StripMol``: the molecule with salt fragments removed.
    #[pyo3(signature = (mol, dont_remove_everything=false))]
    fn strip_mol(&self, py: Python<'_>, mol: &Mol, dont_remove_everything: bool) -> Mol {
        let m = mol.inner.clone();
        Mol::bare(py.detach(|| self.inner.strip_mol(&m, dont_remove_everything)))
    }

    /// ``StripMolWithDeleted`` with counts: ``(mol, deleted)`` where each
    /// ``deleted`` entry is a dict with ``smarts``, ``label``, ``count`` (fragments
    /// removed by that pattern) and ``fragments`` (``(canonical_smiles, count)``
    /// pairs, sorted by SMILES).
    #[pyo3(signature = (mol, dont_remove_everything=false))]
    fn strip_mol_with_deleted<'py>(
        &self,
        py: Python<'py>,
        mol: &Mol,
        dont_remove_everything: bool,
    ) -> PyResult<(Mol, Vec<Bound<'py, PyDict>>)> {
        let m = mol.inner.clone();
        let res = py.detach(|| self.inner.strip(&m, dont_remove_everything));
        let deleted = res
            .deleted
            .iter()
            .map(|d| deleted_to_py(py, d))
            .collect::<PyResult<Vec<_>>>()?;
        Ok((Mol::bare(res.mol), deleted))
    }

    fn __len__(&self) -> usize {
        self.inner.salts().len()
    }

    fn __repr__(&self) -> String {
        format!("SaltRemover({} salts)", self.inner.salts().len())
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySaltRemover>()
}
