//! Molecule-as-query matching and RDKit-style substructure edits.
use std::sync::Arc;

use chematic_chem::substruct_edit::{self, SubstructQuery};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;

use crate::Mol;

/// A query argument: SMARTS text or a concrete molecule.
pub(crate) enum Query {
    Smarts(Arc<chematic_smarts::QueryMolecule>),
    Molecule(Arc<chematic_core::Molecule>),
}

impl Query {
    pub(crate) fn extract(query: &Bound<'_, PyAny>) -> PyResult<Self> {
        if let Ok(mol) = query.extract::<PyRef<'_, Mol>>() {
            return Ok(Self::Molecule(mol.inner.clone()));
        }
        if let Ok(text) = query.extract::<String>() {
            let compiled = crate::misc::cached_smarts(&text)
                .map_err(|e| crate::errors::malformed("smarts", e.to_string()))?;
            return Ok(Self::Smarts(compiled));
        }
        Err(PyTypeError::new_err(
            "query must be a SMARTS string or a chematic.Mol",
        ))
    }

    pub(crate) fn view(&self) -> SubstructQuery<'_> {
        match self {
            Self::Smarts(q) => SubstructQuery::Smarts(q),
            Self::Molecule(m) => SubstructQuery::Molecule(m),
        }
    }
}

/// Substructure matches of a concrete molecule ``query`` in ``mol``.
///
/// RDKit ``mol.GetSubstructMatches(query_mol)`` semantics: equal atomic
/// numbers, a charged or isotope-labelled query atom must agree, H counts are
/// ignored, and bond types (after aromaticity perception) must be equal. Each
/// match lists target atoms in query-atom order. With ``use_chirality=True``
/// (RDKit ``useChirality``), a tetrahedral centre or E/Z double bond that
/// RDKit's ``MolFromSmiles`` keeps in the query must have the same
/// configuration in the target; unspecified query stereo matches anything.
#[pyfunction]
#[pyo3(signature = (mol, query, uniquify=true, max_matches=1000, use_chirality=false))]
fn mol_substruct_matches(
    py: Python<'_>,
    mol: &Mol,
    query: &Mol,
    uniquify: bool,
    max_matches: usize,
    use_chirality: bool,
) -> Vec<Vec<usize>> {
    let (target, query) = (mol.inner.clone(), query.inner.clone());
    py.detach(|| {
        substruct_edit::substruct_matches_mol_with_chirality(
            &target,
            &query,
            chematic_smarts::MolMatchOptions {
                uniquify,
                max_matches,
            },
            use_chirality,
        )
    })
}

/// Whether the concrete molecule ``query`` occurs in ``mol`` (see
/// :func:`mol_substruct_matches`).
#[pyfunction]
#[pyo3(signature = (mol, query, use_chirality=false))]
fn has_mol_substruct(mol: &Mol, query: &Mol, use_chirality: bool) -> bool {
    if !use_chirality {
        return chematic_smarts::has_substruct_mol(&mol.inner, &query.inner);
    }
    !substruct_edit::substruct_matches_mol_with_chirality(
        &mol.inner,
        &query.inner,
        chematic_smarts::MolMatchOptions {
            uniquify: false,
            max_matches: 1,
        },
        true,
    )
    .is_empty()
}

/// ``Chem.DeleteSubstructs``: remove every atom of every unique match.
///
/// ``query`` is SMARTS text or a :class:`Mol`. With ``only_frags=True`` only
/// matches covering a whole fragment are removed.
#[pyfunction]
#[pyo3(signature = (mol, query, only_frags=false, use_chirality=false))]
fn delete_substructs(
    mol: &Mol,
    query: &Bound<'_, PyAny>,
    only_frags: bool,
    use_chirality: bool,
) -> PyResult<Mol> {
    let query = Query::extract(query)?;
    Ok(
        match substruct_edit::delete_substructs_changed(
            &mol.inner,
            query.view(),
            only_frags,
            use_chirality,
        ) {
            Some(result) => Mol::bare(result),
            None => Mol {
                inner: mol.inner.clone(),
                props: Default::default(),
                num_rings_cache: Default::default(),
            },
        },
    )
}

/// ``Chem.ReplaceSubstructs``: one product per unique match (one product
/// with every match replaced when ``replace_all``). Matched atoms are removed
/// and their outside bonds re-attached to ``replacement`` atom
/// ``replacement_connection_point``. Stereocentres keep their configuration.
#[pyfunction]
#[pyo3(signature = (mol, query, replacement, replace_all=false, replacement_connection_point=0, use_chirality=false))]
fn replace_substructs(
    mol: &Mol,
    query: &Bound<'_, PyAny>,
    replacement: &Mol,
    replace_all: bool,
    replacement_connection_point: usize,
    use_chirality: bool,
) -> PyResult<Vec<Mol>> {
    let query = Query::extract(query)?;
    substruct_edit::replace_substructs_changed(
        &mol.inner,
        query.view(),
        &replacement.inner,
        replace_all,
        replacement_connection_point,
        use_chirality,
    )
    .map(|products| match products {
        Some(products) => products.into_iter().map(Mol::bare).collect(),
        None => vec![Mol {
            inner: mol.inner.clone(),
            props: Default::default(),
            num_rings_cache: Default::default(),
        }],
    })
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// ``Chem.ReplaceSidechains``: keep the first ``core`` match and label side
/// chain attachments as ``[1*]``, ``[2*]``, ...; ``None`` without a match.
#[pyfunction]
#[pyo3(signature = (mol, core, use_chirality=false))]
fn replace_sidechains(
    mol: &Mol,
    core: &Bound<'_, PyAny>,
    use_chirality: bool,
) -> PyResult<Option<Mol>> {
    let query = Query::extract(core)?;
    Ok(
        substruct_edit::replace_sidechains_with_chirality(&mol.inner, query.view(), use_chirality)
            .map(Mol::bare),
    )
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(
        m,
        mol_substruct_matches,
        has_mol_substruct,
        delete_substructs,
        replace_substructs,
        replace_sidechains
    )
}
