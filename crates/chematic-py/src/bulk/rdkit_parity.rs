//! RDKit-compatible bulk calculators that go straight from SMILES to results.
//!
//! Each SMILES is parsed and computed in Rust with the GIL released, so no
//! Python `Mol` object is created per row. Results are in input order;
//! `None` marks a SMILES that does not parse (or, for Morgan, a molecule the
//! fingerprint refuses). Values are exactly those of the per-molecule
//! methods (`Mol.rdkit_tpsa`, `Mol.rdkit_ecfp_config`).

use pyo3::prelude::*;
use pyo3::types::PyBytes;
use rayon::prelude::*;

pub(super) fn map_smiles<T: Send>(
    py: Python<'_>,
    smiles: &[String],
    n_threads: Option<usize>,
    compute: impl Fn(&chematic_core::Molecule) -> Option<T> + Sync + Send,
) -> PyResult<Vec<Option<T>>> {
    let one = |text: &String| {
        chematic_smiles::parse(text)
            .ok()
            .and_then(|mol| compute(&mol))
    };
    if matches!(n_threads, Some(0 | 1)) {
        return Ok(py.detach(|| smiles.iter().map(one).collect()));
    }
    crate::smarts_set::run_parallel(py, n_threads, || smiles.par_iter().map(one).collect())
}

/// RDKit-compatible TPSA (``Mol.rdkit_tpsa``) for every SMILES, in input
/// order; ``None`` for a SMILES that does not parse. Runs with the GIL
/// released; ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, n_threads = None))]
pub fn rdkit_tpsa(
    py: Python<'_>,
    smiles: Vec<String>,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<f64>>> {
    map_smiles(py, &smiles, n_threads, |mol| {
        Some(chematic_chem::rdkit_tpsa(mol))
    })
}

/// RDKit-compatible packed Morgan fingerprints (``Mol.rdkit_ecfp_config``)
/// for every SMILES, in input order; ``None`` for a SMILES that does not
/// parse or a molecule the fingerprint refuses. Runs with the GIL released;
/// ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
#[pyfunction]
#[pyo3(signature = (smiles, radius = 2, nbits = 2048, include_chirality = false, n_threads = None))]
pub fn rdkit_morgan<'py>(
    py: Python<'py>,
    smiles: Vec<String>,
    radius: u32,
    nbits: usize,
    include_chirality: bool,
    n_threads: Option<usize>,
) -> PyResult<Vec<Option<Bound<'py, PyBytes>>>> {
    let config = crate::mol_methods::python_rdkit_morgan_config(radius, nbits, include_chirality)?;
    let rows = map_smiles(py, &smiles, n_threads, |mol| {
        crate::mol_methods::rdkit_morgan_bytes(mol, &config, false).ok()
    })?;
    Ok(rows
        .into_iter()
        .map(|row| row.map(|bytes| PyBytes::new(py, &bytes)))
        .collect())
}
