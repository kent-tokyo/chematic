//! Parallel identifier writers: canonical SMILES and InChI straight from
//! SMILES.
//!
//! Each row is parsed and written in Rust with the GIL released; results are
//! in input order and equal the per-molecule ``Mol`` properties. ``None``
//! marks a SMILES that does not parse (or, for ``rdkit_smiles``, a molecule
//! the RDKit port refuses, where ``Mol.rdkit_smiles`` raises).

use super::rdkit_parity::map_smiles;
use pyo3::prelude::*;

/// chematic canonical SMILES (``Mol.smiles``) for every SMILES, in input
/// order; ``None`` for a SMILES that does not parse. Runs with the GIL
/// released; ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn canonical_smiles(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    map_smiles(py, &smiles, n_threads, |mol| {
        Some(chematic_smiles::canonical_smiles(mol))
    })
}

/// RDKit-compatible canonical SMILES (``Mol.rdkit_smiles``) for every
/// SMILES, in input order; ``None`` for a SMILES that does not parse or a
/// molecule for which ``Mol.rdkit_smiles`` raises ``ValueError``. Runs with
/// the GIL released; ``n_threads=None`` uses all cores, ``n_threads=1`` one
/// thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn rdkit_smiles(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    map_smiles(py, &smiles, n_threads, |mol| {
        chematic_smiles::rdkit_canonical_smiles(mol).ok()
    })
}

/// Pure-Rust InChI (``Mol.inchi``) for every SMILES, in input order;
/// ``None`` for a SMILES that does not parse. Runs with the GIL released;
/// ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn inchi(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    map_smiles(py, &smiles, n_threads, |mol| {
        Some(chematic_inchi::inchi(mol))
    })
}

/// Pure-Rust InChIKey (``Mol.inchikey``) for every SMILES, in input order;
/// ``None`` for a SMILES that does not parse. Runs with the GIL released;
/// ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn inchikey(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    map_smiles(py, &smiles, n_threads, |mol| {
        Some(chematic_inchi::inchi_key(&chematic_inchi::inchi(mol)))
    })
}
