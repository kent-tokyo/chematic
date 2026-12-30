//! RDKit-compatible bulk calculators that go straight from SMILES to results.
//!
//! Each SMILES is parsed and computed in Rust with the GIL released, so no
//! Python `Mol` object is created per row. Results are in input order;
//! `None` marks a SMILES that does not parse (or, for Morgan, a molecule the
//! fingerprint refuses). Values are exactly those of the per-molecule
//! methods (`Mol.rdkit_tpsa`, `Mol.rdkit_ecfp_config`).

use ndarray::Array2;
use numpy::{IntoPyArray, PyArray2};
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

/// RDKit-compatible ECFP4 (``Mol.rdkit_ecfp4_numpy``: radius 2, 2048 bits, no
/// chirality) for a list of SMILES, as a NumPy array of shape ``(N, 2048)``
/// with ``dtype=uint8`` (0/1). A SMILES that does not parse, or a molecule the
/// fingerprint refuses, is skipped; with ``keep_invalid=True`` its row is all
/// zeros, so rows stay aligned with the input. Runs with the GIL released;
/// ``n_threads=None`` uses all cores, ``n_threads=1`` one thread.
///
///     fps = chematic.bulk.rdkit_ecfp4(smiles_list, keep_invalid=True)
#[pyfunction]
#[pyo3(signature = (smiles, keep_invalid = false, n_threads = None))]
pub fn rdkit_ecfp4<'py>(
    py: Python<'py>,
    smiles: Vec<String>,
    keep_invalid: bool,
    n_threads: Option<usize>,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let rows = map_smiles(py, &smiles, n_threads, |mol| {
        chematic_fp::rdkit_morgan_ecfp4_bitvec(mol).ok()
    })?;
    let n = rows.iter().filter(|r| keep_invalid || r.is_some()).count();
    let mut matrix = Array2::<u8>::zeros((n, 2048));
    let kept = rows.iter().filter(|r| keep_invalid || r.is_some());
    let cells = matrix.as_slice_mut().expect("a new array is contiguous");
    for (out, row) in cells.as_chunks_mut::<2048>().0.iter_mut().zip(kept) {
        if let Some(fp) = row {
            for (bits, byte) in out.as_chunks_mut::<8>().0.iter_mut().zip(fp.to_le_bytes()) {
                for (k, bit) in bits.iter_mut().enumerate() {
                    *bit = (byte >> k) & 1;
                }
            }
        }
    }
    Ok(matrix.into_pyarray(py))
}
