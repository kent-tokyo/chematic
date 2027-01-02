use ndarray::{Array1, Array2};
use numpy::{IntoPyArray, PyArray1, PyArray2};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::prelude::*;

use crate::Mol;
use crate::bulk_rdkit::rdkit_descriptors;

#[path = "bulk/rdkit_parity.rs"]
mod rdkit_parity;
use rdkit_parity::{rdkit_ecfp4, rdkit_morgan, rdkit_tpsa};
#[path = "bulk/identifiers.rs"]
mod identifiers;
use identifiers::{
    approximate_inchi, approximate_inchikey, canonical_smiles, inchi, inchikey, rdkit_smiles,
    standard_inchi, standard_inchikey,
};
#[path = "bulk/sdf.rs"]
mod sdf;
use sdf::{ParallelSdfBatchIter, iter_sdf, read_sdf};

mod descriptor_columns;
use descriptor_columns::*;

// ---------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------

fn parse_parallel(smiles: &[String]) -> Vec<Option<chematic_core::Molecule>> {
    smiles
        .par_iter()
        .map(|s| chematic_smiles::parse(s).ok())
        .collect()
}

/// Parse a list of SMILES strings in parallel.
///
/// Returns a list of ``Mol`` objects (or ``None`` for invalid SMILES).
/// Invalid entries are silently skipped — check for ``None`` if needed.
///
///     mols = chematic.bulk.parse(["CCO", "c1ccccc1", "INVALID"])
///     valid = [m for m in mols if m is not None]
#[pyfunction]
pub fn parse(smiles: Vec<String>) -> Vec<Option<Mol>> {
    parse_parallel(&smiles)
        .into_iter()
        .map(|opt| opt.map(Mol::from_smiles_parsed))
        .collect()
}

/// A batch input: a SMILES string, or a molecule already read.
enum Source<'py> {
    Smiles(String),
    Molecule(PyRef<'py, Mol>),
}

fn sources<'py>(molecules: &[Bound<'py, PyAny>]) -> PyResult<Vec<Source<'py>>> {
    molecules
        .iter()
        .enumerate()
        .map(|(i, item)| {
            if let Ok(mol) = item.cast::<Mol>() {
                Ok(Source::Molecule(mol.try_borrow()?))
            } else if let Ok(s) = item.extract::<String>() {
                Ok(Source::Smiles(s))
            } else {
                Err(pyo3::exceptions::PyTypeError::new_err(format!(
                    "molecules[{i}] must be a SMILES string or a chematic.Mol"
                )))
            }
        })
        .collect()
}

/// `f` of every input in parallel with the GIL released; `None` where a
/// SMILES does not parse.
fn map_molecules<T: Send>(
    py: Python<'_>,
    molecules: &[Bound<'_, PyAny>],
    f: impl Fn(&chematic_core::Molecule) -> T + Send + Sync,
) -> PyResult<Vec<Option<T>>> {
    let sources = sources(molecules)?;
    let inputs: Vec<Result<&str, &chematic_core::Molecule>> = sources
        .iter()
        .map(|source| match source {
            Source::Smiles(s) => Ok(s.as_str()),
            Source::Molecule(m) => Err(&*m.inner),
        })
        .collect();
    Ok(py.detach(|| {
        inputs
            .par_iter()
            .map(|input| match input {
                Ok(s) => chematic_smiles::parse(s).ok().map(|m| f(&m)),
                Err(m) => Some(f(m)),
            })
            .collect()
    }))
}

/// One row of `width` 0/1 bytes per input. An invalid SMILES is dropped, or
/// left as zeros when `keep_invalid` is set.
fn fingerprint_matrix<'py, F: Send + Sync>(
    py: Python<'py>,
    molecules: &[Bound<'py, PyAny>],
    keep_invalid: bool,
    width: usize,
    fingerprint: impl Fn(&chematic_core::Molecule) -> F + Send + Sync,
    bit: impl Fn(&F, usize) -> bool + Send + Sync,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    let mut fingerprints = map_molecules(py, molecules, fingerprint)?;
    if !keep_invalid {
        fingerprints.retain(Option::is_some);
    }
    let n = fingerprints.len();
    let mut flat = vec![0u8; n * width];
    py.detach(|| {
        flat.par_chunks_mut(width)
            .zip(&fingerprints)
            .for_each(|(row, fp)| {
                if let Some(fp) = fp {
                    for (i, byte) in row.iter_mut().enumerate() {
                        *byte = u8::from(bit(fp, i));
                    }
                }
            });
    });
    Ok(Array2::from_shape_vec((n, width), flat)
        .expect("shape mismatch")
        .into_pyarray(py))
}

/// Mordred 2D descriptors for many molecules (SMILES strings and/or
/// :class:`Mol` objects), computed in parallel.
///
/// Returns ``(names, values, valid)``: the 1613 names, a ``float64`` array of
/// shape ``(len(molecules), 1613)`` and a flag per row. A SMILES that does not
/// parse gives a row of NaN and ``False``, so rows never shift.
///
///     names, values, _ = chematic.bulk.mordred(smiles)
///     df = pd.DataFrame(values, columns=names)
#[pyfunction]
#[allow(clippy::type_complexity)]
pub fn mordred<'py>(
    py: Python<'py>,
    molecules: Vec<Bound<'py, PyAny>>,
) -> PyResult<(Vec<&'static str>, Bound<'py, PyArray2<f64>>, Vec<bool>)> {
    let names = chematic_chem::mordred::mordred_names().to_vec();
    let rows = map_molecules(py, &molecules, |m| {
        chematic_chem::mordred::mordred_descriptors(m)
    })?;
    let mut values = Array2::<f64>::from_elem((rows.len(), names.len()), f64::NAN);
    for (i, row) in rows.iter().enumerate() {
        for (j, (_, v)) in row.iter().flatten().enumerate() {
            values[[i, j]] = *v;
        }
    }
    let valid = rows.iter().map(Option::is_some).collect();
    Ok((names, values.into_pyarray(py), valid))
}

// ---------------------------------------------------------------------------
// bulk.ecfp4 — batch ECFP4 fingerprints as numpy (N, 2048) uint8
// ---------------------------------------------------------------------------

/// Compute ECFP4 fingerprints in parallel for a list of SMILES strings and/or
/// :class:`Mol` objects.
///
/// Returns a numpy array of shape ``(N, 2048)`` with ``dtype=uint8`` (0/1).
/// Invalid SMILES are silently skipped; ``N`` equals the number of valid molecules.
/// With ``keep_invalid=True``, ``N`` equals ``len(smiles)`` and the row of an
/// invalid SMILES is all zeros (find them with :meth:`parse`), so rows stay
/// aligned with a target column.
///
///     fps = chematic.bulk.ecfp4(smiles_list)  # shape (N, 2048)
///
///     # Use directly with scikit-learn:
///     from sklearn.decomposition import PCA
///     pca = PCA(n_components=50)
///     coords = pca.fit_transform(fps.astype(float))
#[pyfunction]
#[pyo3(signature = (smiles, keep_invalid = false))]
pub fn ecfp4<'py>(
    py: Python<'py>,
    smiles: Vec<Bound<'py, PyAny>>,
    keep_invalid: bool,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    fingerprint_matrix(
        py,
        &smiles,
        keep_invalid,
        2048,
        chematic_fp::ecfp4,
        |fp, i| fp.get(i),
    )
}

// ---------------------------------------------------------------------------
// bulk.maccs — batch MACCS 166-bit as numpy (N, 166) uint8
// ---------------------------------------------------------------------------

/// Compute MACCS 166-bit fingerprints for a list of SMILES in parallel.
///
/// Returns a numpy array of shape ``(N, 166)`` with ``dtype=uint8`` (0/1).
/// Invalid SMILES are silently skipped unless ``keep_invalid=True``, which keeps
/// one row per input (all zeros for an invalid SMILES).
#[pyfunction]
#[pyo3(signature = (smiles, keep_invalid = false))]
pub fn maccs<'py>(
    py: Python<'py>,
    smiles: Vec<Bound<'py, PyAny>>,
    keep_invalid: bool,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    fingerprint_matrix(
        py,
        &smiles,
        keep_invalid,
        166,
        chematic_fp::maccs,
        |fp, i| fp.get(i),
    )
}

/// PubChem 881 substructure keys for a list of SMILES in parallel, as a numpy
/// array of shape ``(N, 881)``, ``dtype=uint8``. ``keep_invalid`` as for ``ecfp4``.
#[pyfunction]
#[pyo3(signature = (smiles, keep_invalid = false))]
pub fn pubchem_fp<'py>(
    py: Python<'py>,
    smiles: Vec<Bound<'py, PyAny>>,
    keep_invalid: bool,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    const N: usize = chematic_fp::PUBCHEM_BITS;
    fingerprint_matrix(
        py,
        &smiles,
        keep_invalid,
        N,
        chematic_fp::pubchem_fp,
        |fp, i| fp.get(i),
    )
}

/// Klekota-Roth 4860 keys for a list of SMILES in parallel, as a numpy array
/// of shape ``(N, 4860)``, ``dtype=uint8``. ``keep_invalid`` as for ``ecfp4``.
#[pyfunction]
#[pyo3(signature = (smiles, keep_invalid = false))]
pub fn klekota_roth<'py>(
    py: Python<'py>,
    smiles: Vec<Bound<'py, PyAny>>,
    keep_invalid: bool,
) -> PyResult<Bound<'py, PyArray2<u8>>> {
    const N: usize = chematic_fp::KLEKOTA_ROTH_BITS;
    fingerprint_matrix(
        py,
        &smiles,
        keep_invalid,
        N,
        chematic_fp::klekota_roth,
        |fp, i| fp.get(i),
    )
}

// ---------------------------------------------------------------------------
// bulk.descriptors — parallel descriptor computation
// ---------------------------------------------------------------------------

/// Compute 55+ descriptors for a list of SMILES in parallel.
///
/// Returns a list of dicts. Each dict matches the output of ``mol.descriptors()``.
/// Invalid SMILES are silently skipped unless ``keep_invalid=True``, which keeps
/// one entry per input (``None`` for an invalid SMILES).
///
///     descs = chematic.bulk.descriptors(smiles_list)
///
///     # Build a Pandas DataFrame in one line:
///     import pandas as pd
///     df = pd.DataFrame(chematic.bulk.descriptors(smiles_list))
#[pyfunction]
#[pyo3(signature = (smiles, keep_invalid = false))]
pub fn descriptors<'py>(
    py: Python<'py>,
    smiles: Vec<String>,
    keep_invalid: bool,
) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    let records = py.detach(|| {
        smiles
            .par_iter()
            .map(|smiles| {
                chematic_smiles::parse(smiles)
                    .ok()
                    .map(|molecule| compute_descriptor_record(&molecule))
            })
            .collect::<Vec<_>>()
    });
    records
        .into_iter()
        .filter(|record| keep_invalid || record.is_some())
        .map(|record| {
            record
                .map(|r| descriptor_record_to_pydict(py, r))
                .transpose()
        })
        .collect()
}

// ---------------------------------------------------------------------------
// bulk.descriptors_array — columnar numpy output
// ---------------------------------------------------------------------------

/// Compute descriptors and return selected columns as numpy arrays.
///
/// Returns a dict mapping each requested column name to a 1-D numpy array.
/// Float columns use ``float64``; bool columns use ``bool``; optional float
/// columns (``pka_acid``, ``pka_base``) use ``float64`` with ``NaN`` for None.
///
/// Raises ``ValueError`` for unknown column names.
///
///     result = chematic.bulk.descriptors_array(smiles, ["mw", "logp", "tpsa"])
///     df = pd.DataFrame(result)      # fast, no per-molecule dict allocation
///     mw = result["mw"]              # numpy.ndarray, dtype float64
#[pyfunction]
pub fn descriptors_array<'py>(
    py: Python<'py>,
    smiles: Vec<String>,
    columns: Vec<String>,
) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let plan = DescriptorColumnPlan::new(&columns)?;
    let rows = py.detach(|| {
        smiles
            .par_iter()
            .filter_map(|smiles| chematic_smiles::parse(smiles).ok())
            .map(|molecule| SelectedDescriptorContext::new(&molecule, &plan).into_row())
            .collect::<Vec<_>>()
    });
    materialize_descriptor_columns(py, &rows, &columns)
}

// ---------------------------------------------------------------------------
// bulk.tanimoto — pairwise Tanimoto similarity matrix
// ---------------------------------------------------------------------------

/// Compute an M×N Tanimoto similarity matrix (ECFP4) in parallel.
///
/// Args:
///     smiles_a: list of M SMILES strings (query molecules)
///     smiles_b: list of N SMILES strings (database molecules)
///
/// Returns:
///     numpy array of shape ``(M, N)`` with ``dtype=float32``.
///     Invalid SMILES are silently skipped.
///
///     # Self-similarity matrix:
///     sim = chematic.bulk.tanimoto(smiles, smiles)
///     # → (N, N) matrix; diagonal ≈ 1.0
///
///     # Query vs database:
///     sim = chematic.bulk.tanimoto(query_smiles, db_smiles)
///     # → (len(query_smiles), len(db_smiles))
#[pyfunction]
pub fn tanimoto<'py>(
    py: Python<'py>,
    smiles_a: Vec<String>,
    smiles_b: Vec<String>,
) -> Bound<'py, PyArray2<f32>> {
    let fps_a: Vec<chematic_fp::bitvec::BitVec2048> = smiles_a
        .par_iter()
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .map(|mol| chematic_fp::ecfp4(&mol))
        .collect();

    let fps_b: Vec<chematic_fp::bitvec::BitVec2048> = smiles_b
        .par_iter()
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .map(|mol| chematic_fp::ecfp4(&mol))
        .collect();

    let m = fps_a.len();
    let n = fps_b.len();

    if m == 0 || n == 0 {
        return Array2::<f32>::zeros((m, n)).into_pyarray(py);
    }

    // Re-use the existing Rust bulk Tanimoto matrix (row-major flat Vec)
    let flat = chematic_fp::bulk::tanimoto_matrix_parallel(&fps_a, &fps_b);
    Array2::from_shape_vec((m, n), flat)
        .expect("shape mismatch")
        .into_pyarray(py)
}

// ---------------------------------------------------------------------------
// bulk.tanimoto_search — 1:N similarity search
// ---------------------------------------------------------------------------

/// Compute Tanimoto similarity between one query molecule and N database molecules.
///
/// Returns a numpy array of shape ``(N,)`` with ``dtype=float32``.
///
///     scores = chematic.bulk.tanimoto_search("c1ccccc1", db_smiles)
///     top10_idx = np.argsort(scores)[::-1][:10]
#[pyfunction]
pub fn tanimoto_search<'py>(
    py: Python<'py>,
    query: String,
    smiles: Vec<String>,
) -> PyResult<Bound<'py, PyArray1<f32>>> {
    let query_mol = chematic_smiles::parse(&query)
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
    let query_fp = chematic_fp::ecfp4(&query_mol);

    let db_fps: Vec<chematic_fp::bitvec::BitVec2048> = smiles
        .par_iter()
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .map(|mol| chematic_fp::ecfp4(&mol))
        .collect();

    if db_fps.is_empty() {
        return Ok(Array1::<f32>::zeros(0).into_pyarray(py));
    }

    let scores = chematic_fp::bulk::tanimoto_slice(&query_fp, &db_fps);
    Ok(Array1::from_vec(scores).into_pyarray(py))
}

// ---------------------------------------------------------------------------
// bulk.map4 — batch MAP4 fingerprints as numpy (N, 1024) uint32
// ---------------------------------------------------------------------------

/// Compute MAP4 fingerprints for a list of SMILES in parallel.
///
/// Returns a numpy array of shape ``(N, 1024)`` with ``dtype=uint32``.
/// Use :func:`chematic.tanimoto_map4` (not :func:`chematic.tanimoto`) for similarity.
/// Invalid SMILES are silently skipped.
///
///     fps = chematic.bulk.map4(smiles_list)  # shape (N, 1024), dtype uint32
#[pyfunction]
pub fn map4<'py>(py: Python<'py>, smiles: Vec<String>) -> Bound<'py, PyArray2<u32>> {
    let fps: Vec<Vec<u32>> = smiles
        .par_iter()
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .map(|mol| chematic_fp::map4_default(&mol))
        .collect();

    let n = fps.len();
    if n == 0 {
        return Array2::<u32>::zeros((0, 1024)).into_pyarray(py);
    }
    let flat: Vec<u32> = fps.into_iter().flatten().collect();
    Array2::from_shape_vec((n, 1024), flat)
        .expect("shape mismatch")
        .into_pyarray(py)
}

// ---------------------------------------------------------------------------
// bulk.hdf — parallel Hyper-Dimensional Fingerprints
// ---------------------------------------------------------------------------

/// Compute HDF fingerprints for a list of SMILES in parallel.
///
/// Returns a numpy array of shape ``(N, dim)`` with ``dtype=float32`` where
/// each row is a unit-norm HD vector.  Invalid SMILES produce all-zero rows.
///
/// Args:
///     smiles: list of SMILES strings
///     dim: vector dimension (default 1024)
///     radius: neighborhood radius (default 2)
///     seed: reproducibility seed (default 42)
///
///     fps = chematic.bulk.hdf(["CCO", "c1ccccc1"], dim=512)
///     sims = fps @ fps.T          # cosine similarity matrix (N×N)
#[pyfunction]
#[pyo3(signature = (smiles, dim = 1024, radius = 2, seed = 42))]
pub fn hdf<'py>(
    py: Python<'py>,
    smiles: Vec<String>,
    dim: usize,
    radius: usize,
    seed: u64,
) -> Bound<'py, PyArray2<f32>> {
    let config = chematic_fp::HdfConfig { dim, radius, seed };
    let fps: Vec<Vec<f32>> = smiles
        .par_iter()
        .map(|s| {
            chematic_smiles::parse(s)
                .map(|mol| chematic_fp::hdf(&mol, &config).0)
                .unwrap_or_else(|_| vec![0.0f32; dim])
        })
        .collect();

    let n = fps.len();
    if n == 0 {
        return Array2::<f32>::zeros((0, dim)).into_pyarray(py);
    }
    let flat: Vec<f32> = fps.into_iter().flatten().collect();
    Array2::from_shape_vec((n, dim), flat)
        .expect("shape mismatch")
        .into_pyarray(py)
}

// ---------------------------------------------------------------------------
// bulk.substructure_search — parallel SMARTS screen
// ---------------------------------------------------------------------------

/// Screen a list of SMILES against a SMARTS pattern in parallel.
///
/// Returns a ``list[bool]`` of length N (same order as ``smiles``).
/// ``True`` if the molecule matches; ``False`` if it does not match or if the
/// SMILES is invalid.  The SMARTS is compiled once and shared across threads.
///
///     hits = chematic.bulk.substructure_search("[nH]", smiles_list)
///     actives = [s for s, h in zip(smiles_list, hits) if h]
#[pyfunction]
#[pyo3(signature = (smarts, smiles, use_chirality=true))]
pub fn substructure_search(
    smarts: &str,
    smiles: Vec<String>,
    use_chirality: bool,
) -> PyResult<Vec<bool>> {
    let query = chematic_smarts::parse_smarts(smarts)
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
    // Stop at the first embedding per molecule instead of enumerating every
    // match — this is an existence screen, not a match-collection call.
    let config = chematic_smarts::MatchConfig {
        max_matches: Some(1),
        uniquify: false,
        use_chirality,
        ..chematic_smarts::MatchConfig::default()
    };

    let results: Vec<bool> = smiles
        .par_iter()
        .map(|smi| {
            chematic_smiles::parse(smi)
                .map(|mol| chematic_smarts::has_match_perceived(&query, &mol, &config))
                .unwrap_or(false)
        })
        .collect();

    Ok(results)
}

// ---------------------------------------------------------------------------
// bulk.substructure_match — parallel SMARTS screen over pre-parsed Mol objects
// ---------------------------------------------------------------------------

/// Screen a list of pre-parsed :class:`Mol` objects against a SMARTS pattern in parallel.
///
/// Unlike :func:`bulk.substructure_search` (which re-parses SMILES on every call),
/// this function accepts already-parsed molecules — avoiding re-parsing overhead
/// when screening the same collection multiple times.
///
/// Returns the **indices** of matching molecules in the input list.
///
///     mols = [m for m in chematic.bulk.parse(smiles_list) if m is not None]
///     hits = chematic.bulk.substructure_match("[OH]", mols)
///     # hits = [2, 5, 11, ...]  — indices into mols
#[pyfunction]
#[pyo3(signature = (smarts, mols, use_chirality=true))]
pub fn substructure_match(
    smarts: &str,
    mols: Vec<Mol>,
    use_chirality: bool,
) -> PyResult<Vec<usize>> {
    let query = chematic_smarts::parse_smarts(smarts)
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
    // Stop at the first embedding per molecule instead of enumerating every
    // match — this is an existence screen, not a match-collection call.
    let config = chematic_smarts::MatchConfig {
        max_matches: Some(1),
        uniquify: false,
        use_chirality,
        ..chematic_smarts::MatchConfig::default()
    };

    let indices: Vec<usize> = mols
        .par_iter()
        .enumerate()
        .filter_map(|(i, m)| {
            if chematic_smarts::has_match_perceived(&query, &m.inner, &config) {
                Some(i)
            } else {
                None
            }
        })
        .collect();

    Ok(indices)
}

// ---------------------------------------------------------------------------
// bulk.generate_3d — parallel 3D coordinate generation
// ---------------------------------------------------------------------------

/// Generate 3D coordinates for a list of SMILES strings in parallel.
///
/// Returns a list of coordinate arrays ``[[x, y, z], ...]``, one per heavy
/// atom.  Invalid SMILES or molecules that fail 3D generation return ``None``.
///
/// Parameters
/// ----------
/// smiles : list[str]
///     Input SMILES strings.
/// method : {"etkdg", "dreiding"}
///     Algorithm used.  ``"etkdg"`` (default) is RDKit-compatible ETKDG
///     (seed 42), with DREIDING-minimised coordinates when embedding fails.
///     ``"dreiding"`` uses the DREIDING force field only.
///
/// Examples
/// --------
///     coords = chematic.bulk.generate_3d(["CCO", "c1ccccc1"])
///     # coords[0] = [[x0,y0,z0], [x1,y1,z1], ...]  (one row per heavy atom)
#[pyfunction]
#[pyo3(signature = (smiles, *, method = "etkdg"))]
pub fn generate_3d(smiles: Vec<String>, method: &str) -> Vec<Option<Vec<[f64; 3]>>> {
    let use_etkdg = method != "dreiding";
    smiles
        .par_iter()
        .map(|s| {
            let mol = chematic_smiles::parse(s).ok()?;
            let coords = if use_etkdg {
                crate::mol_methods::embedded_coords(&mol)
            } else {
                chematic_3d::generate_and_minimize_dreiding(&mol)
            };
            let pts: Vec<[f64; 3]> = (0..mol.atom_count() as u32)
                .map(|i| {
                    let p = coords.get(chematic_core::AtomIdx(i));
                    [p.x, p.y, p.z]
                })
                .collect();
            Some(pts)
        })
        .collect()
}

// ---------------------------------------------------------------------------
// bulk.tanimoto_matrix — all-pairs Tanimoto similarity matrix
// ---------------------------------------------------------------------------

/// Compute the all-pairs ECFP4 Tanimoto similarity matrix for a list of SMILES.
///
/// Returns a numpy array of shape ``(N, N)`` with ``dtype=float32``.
/// Molecules that fail to parse are silently excluded; the matrix rows/columns
/// correspond only to successfully parsed molecules.
///
/// Parameters
/// ----------
/// smiles : list[str]
///     Input SMILES strings.
///
/// Examples
/// --------
///     mat = chematic.bulk.tanimoto_matrix(["CCO", "c1ccccc1", "CC(=O)O"])
///     # mat.shape == (3, 3);  mat[i, j] == Tanimoto(smiles[i], smiles[j])
#[pyfunction]
pub fn tanimoto_matrix<'py>(py: Python<'py>, smiles: Vec<String>) -> Bound<'py, PyArray2<f32>> {
    let fps: Vec<chematic_fp::bitvec::BitVec2048> = smiles
        .par_iter()
        .filter_map(|s| chematic_smiles::parse(s).ok())
        .map(|mol| chematic_fp::ecfp4(&mol))
        .collect();

    let n = fps.len();
    if n == 0 {
        return Array2::<f32>::zeros((0, 0)).into_pyarray(py);
    }

    let flat = chematic_fp::bulk::tanimoto_matrix_parallel(&fps, &fps);
    Array2::from_shape_vec((n, n), flat)
        .expect("shape mismatch in tanimoto_matrix")
        .into_pyarray(py)
}

// ---------------------------------------------------------------------------
// bulk.standardize — batch molecule standardization
// ---------------------------------------------------------------------------

/// Standardize a list of :class:`Mol` objects in parallel.
///
/// Applies the default standardization pipeline to each molecule:
/// largest-fragment selection, charge neutralization, and canonical tautomer.
/// All molecules succeed (standardization never fails); the output list has
/// the same length as the input.
///
/// Parameters
/// ----------
/// mols : list[Mol]
///     Pre-parsed molecules (e.g. from :func:`bulk.parse`).
///
/// Examples
/// --------
///     mols = chematic.bulk.parse(["CC(=O)[O-].[Na+]", "Oc1ccccc1"])
///     valid = [m for m in mols if m is not None]
///     std = chematic.bulk.standardize(valid)
///     # Na+ salt → neutral acid; phenol → canonical tautomer
#[pyfunction]
pub fn standardize(mols: Vec<Mol>) -> Vec<Mol> {
    let opts = chematic_chem::StandardizeOptions::default();
    mols.par_iter()
        .map(|m| {
            let s = chematic_chem::standardize(&m.inner, &opts);
            Mol::bare(s)
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Register the bulk submodule
// ---------------------------------------------------------------------------

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(
        m,
        parse,
        ecfp4,
        maccs,
        pubchem_fp,
        klekota_roth,
        mordred,
        map4,
        hdf,
        descriptors,
        descriptors_array,
        tanimoto,
        tanimoto_search,
        substructure_search,
        substructure_match,
        generate_3d,
        tanimoto_matrix,
        standardize,
        rdkit_descriptors,
        rdkit_tpsa,
        rdkit_morgan,
        rdkit_ecfp4,
        canonical_smiles,
        rdkit_smiles,
        inchi,
        inchikey,
        approximate_inchi,
        approximate_inchikey,
        standard_inchi,
        standard_inchikey,
        read_sdf,
        iter_sdf,
    )?;
    m.add_class::<ParallelSdfBatchIter>()
}
