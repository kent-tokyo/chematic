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

/// Non-standard pure-Rust identifier (``Mol.approximate_inchi``) for every SMILES,
/// in input order; ``None`` for a SMILES that does not parse. Use
/// ``bulk.standard_inchi`` for database lookup. Runs with the GIL released;
/// ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn approximate_inchi(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    map_smiles(py, &smiles, n_threads, |mol| {
        Some(chematic_inchi::approximate_inchi(mol))
    })
}

/// Deprecated name of ``bulk.approximate_inchi``; warns once per call.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn inchi(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    crate::warn_inchi_deprecated(py, "bulk.inchi", "standard_inchi", "approximate_inchi")?;
    approximate_inchi(py, smiles, n_threads)
}

/// Non-standard pure-Rust identifier (``Mol.approximate_inchikey``) for every SMILES,
/// in input order; ``None`` for a SMILES that does not parse. Use
/// ``bulk.standard_inchikey`` for database lookup. Runs with the GIL released;
/// ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn approximate_inchikey(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    map_smiles(py, &smiles, n_threads, |mol| {
        Some(chematic_inchi::approximate_inchi_key(
            &chematic_inchi::approximate_inchi(mol),
        ))
    })
}

/// Deprecated name of ``bulk.approximate_inchikey``; warns once per call.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn inchikey(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    crate::warn_inchi_deprecated(
        py,
        "bulk.inchikey",
        "standard_inchikey",
        "approximate_inchikey",
    )?;
    approximate_inchikey(py, smiles, n_threads)
}

/// Standard IUPAC InChI (``Mol.standard_inchi``) for every SMILES, in
/// input order; ``None`` for a SMILES that does not parse or a molecule the
/// InChI library refuses. Raises ``RuntimeError`` in a build without the
/// ``native-inchi`` feature. Runs with the GIL released; ``n_threads=None``
/// uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn standard_inchi(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    #[cfg(feature = "native-inchi")]
    {
        map_smiles(py, &smiles, n_threads, |mol| {
            chematic_inchi::standard_inchi(mol).ok()
        })
    }
    #[cfg(not(feature = "native-inchi"))]
    {
        let _ = (py, smiles, n_threads);
        Err(pyo3::exceptions::PyRuntimeError::new_err(
            "standard_inchi requires the native-inchi feature",
        ))
    }
}

/// Standard IUPAC InChIKey (``Mol.standard_inchikey``), for database lookup, for every SMILES, in
/// input order; ``None`` for a SMILES that does not parse or a molecule the
/// InChI library refuses. Raises ``RuntimeError`` in a build without the
/// ``native-inchi`` feature. Runs with the GIL released; ``n_threads=None``
/// uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn standard_inchikey(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<String>>> {
    #[cfg(feature = "native-inchi")]
    {
        map_smiles(py, &smiles, n_threads, |mol| {
            chematic_inchi::standard_inchi(mol)
                .and_then(|inchi| chematic_inchi::standard_inchi_key(&inchi))
                .ok()
        })
    }
    #[cfg(not(feature = "native-inchi"))]
    {
        let _ = (py, smiles, n_threads);
        Err(pyo3::exceptions::PyRuntimeError::new_err(
            "standard_inchikey requires the native-inchi feature",
        ))
    }
}
