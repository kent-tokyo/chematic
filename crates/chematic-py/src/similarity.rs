//! Similarity/fingerprint comparison bindings (Tanimoto/Dice/Tversky variants, clustering, alignment).

use crate::Mol;
use crate::fingerprint_similarity::{
    fp_list, popcount, tanimoto_bytes, tanimoto_bytes_with_counts,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;

fn parse_indexed_smiles(smiles: &[String]) -> (Vec<usize>, Vec<chematic_core::Molecule>) {
    let parsed: Vec<Option<chematic_core::Molecule>> = smiles
        .par_iter()
        .map(|smiles| chematic_smiles::parse(smiles).ok())
        .collect();
    parsed
        .into_iter()
        .enumerate()
        .filter_map(|(index, mol)| mol.map(|mol| (index, mol)))
        .unzip()
}

fn remap_scores<T>(scores: Vec<(usize, T)>, original_indices: &[usize]) -> Vec<(usize, T)> {
    scores
        .into_iter()
        .map(|(parsed_index, score)| (original_indices[parsed_index], score))
        .collect()
}

/// Tanimoto similarity between two fingerprint byte arrays.
///
/// Works with any equal-length ``bytes`` objects (ECFP4, ECFP6, MACCS, …)::
///
///     sim = chematic.tanimoto(mol1.ecfp4(), mol2.ecfp4())
#[pyfunction]
fn tanimoto(a: &[u8], b: &[u8]) -> PyResult<f64> {
    tanimoto_bytes(a, b).map_err(|error| PyValueError::new_err(error.to_string()))
}

/// Screen a SMILES library by 3D shape similarity to a query molecule.
///
/// Returns ``[(index, similarity), ...]`` sorted by decreasing similarity.
/// 3D coordinates are auto-generated via distance geometry for each molecule.
/// Invalid SMILES are skipped; returned indices always refer to ``smiles_list``.
///
///     hits = chematic.shape_screen(query, smiles_list)
///     for idx, sim in hits[:10]:
///         print(f"{smiles_list[idx]}  sim={sim:.3f}")
#[pyfunction]
fn shape_screen(query: &Mol, smiles_list: Vec<String>) -> Vec<(usize, f64)> {
    let (original_indices, mols) = parse_indexed_smiles(&smiles_list);
    let refs: Vec<&chematic_core::Molecule> = mols.iter().collect();
    remap_scores(
        chematic_3d::shape_screen(&query.inner, &refs),
        &original_indices,
    )
}

/// RDKit-compatible 12-value USR descriptor for supplied 3D coordinates.
///
/// Include explicit hydrogens in ``coords`` when comparing with an RDKit
/// conformer that contains them. Missing or nonfinite coordinates raise
/// ``ValueError``.
#[pyfunction]
fn rdkit_usr_descriptors(coords: Vec<[f64; 3]>) -> PyResult<Vec<f64>> {
    chematic_3d::rdkit_usr_descriptors(&coords)
        .map(|values| values.to_vec())
        .map_err(|error| PyValueError::new_err(error.to_string()))
}

/// Estimate MAP4 Tanimoto similarity between two MAP4 fingerprints.
///
/// ``a`` and ``b`` must be lists of 1024 integers as returned by :meth:`Mol.map4`.
/// Returns a value in [0, 1].
///
///     sim = chematic.tanimoto_map4(mol1.map4(), mol2.map4())
#[pyfunction]
fn tanimoto_map4(a: Vec<u32>, b: Vec<u32>) -> f64 {
    chematic_fp::tanimoto_map4(&a, &b)
}

/// ECFP4 fingerprints with their bit counts, so that all-pairs comparisons
/// count each fingerprint only once.
fn counted_fingerprints(mols: &[chematic_core::Molecule]) -> Vec<(chematic_fp::BitVec2048, u32)> {
    mols.par_iter()
        .map(|mol| {
            let fp = chematic_fp::ecfp4(mol);
            let count = fp.popcount();
            (fp, count)
        })
        .collect()
}

fn counted_tanimoto(a: &(chematic_fp::BitVec2048, u32), b: &(chematic_fp::BitVec2048, u32)) -> f64 {
    a.0.tanimoto_with_counts_f64(&b.0, a.1, b.1)
}

/// Whether two fingerprints with these bit counts can have a Tanimoto
/// similarity of at least `cutoff`. The similarity is never above the ratio of
/// the smaller count to the larger, so a pair below it needs no bit comparison.
fn can_reach(a: u32, b: u32, cutoff: f64) -> bool {
    let (small, large) = (a.min(b), a.max(b));
    large == 0 || f64::from(small) / f64::from(large) >= cutoff
}

/// For each entry, the others at least `cutoff` similar to it, ascending.
fn neighbour_lists(fingerprints: &[(chematic_fp::BitVec2048, u32)], cutoff: f64) -> Vec<Vec<u32>> {
    let later: Vec<Vec<u32>> = fingerprints
        .par_iter()
        .enumerate()
        .map(|(i, a)| {
            (i + 1..fingerprints.len())
                .filter(|&j| {
                    let b = &fingerprints[j];
                    can_reach(a.1, b.1, cutoff) && counted_tanimoto(a, b) >= cutoff
                })
                .map(|j| j as u32)
                .collect()
        })
        .collect();
    let mut all: Vec<Vec<u32>> = vec![Vec::new(); later.len()];
    for (i, list) in later.iter().enumerate() {
        for &j in list {
            all[j as usize].push(i as u32);
        }
    }
    for (list, mut after) in all.iter_mut().zip(later) {
        list.append(&mut after);
    }
    all
}

/// The default first MaxMin pick: the entry with the largest total distance to
/// all others, the last of them on a tie, as in `chematic_chem`.
fn most_distant(fingerprints: &[(chematic_fp::BitVec2048, u32)]) -> Option<usize> {
    let totals: Vec<f64> = fingerprints
        .par_iter()
        .map(|a| {
            fingerprints
                .iter()
                .map(|b| 1.0 - counted_tanimoto(a, b))
                .sum()
        })
        .collect();
    (0..totals.len()).max_by(|&a, &b| totals[a].total_cmp(&totals[b]))
}

/// Butina clustering — group molecules by ECFP4 Tanimoto similarity.
///
/// Returns a list of clusters; each cluster is a list of SMILES indices (centroid first).
/// Clusters are sorted by size (largest first).
/// Invalid SMILES are skipped without renumbering the remaining entries.
///
/// Args:
///     smiles: list of SMILES strings.
///     cutoff: Tanimoto similarity threshold (default 0.65 — molecules ≥ cutoff → same cluster).
///
///     clusters = chematic.butina_cluster(smiles, 0.65)
///     for c in clusters[:5]:
///         print(f"cluster centroid: {smiles[c[0]]}, size: {len(c)}")
#[pyfunction]
#[pyo3(signature = (smiles, cutoff = 0.65))]
fn butina_cluster(py: Python<'_>, smiles: Vec<String>, cutoff: f64) -> Vec<Vec<usize>> {
    let (original_indices, mols) = parse_indexed_smiles(&smiles);
    let fingerprints = counted_fingerprints(&mols);
    py.detach(|| chematic_chem::butina_cluster_neighbors(&neighbour_lists(&fingerprints, cutoff)))
        .into_iter()
        .map(|cluster| {
            cluster
                .into_iter()
                .map(|parsed_index| original_indices[parsed_index])
                .collect()
        })
        .collect()
}

/// Cluster a lower-triangular distance array using RDKit's default Butina ordering.
/// The array contains (1, 0), (2, 0), (2, 1), and subsequent rows.
/// Returns clusters in selection order with each centroid first.
#[pyfunction]
fn butina_cluster_distances(
    distances: Vec<f64>,
    n: usize,
    cutoff: f64,
) -> PyResult<Vec<Vec<usize>>> {
    chematic_chem::butina_cluster_distances(&distances, n, cutoff).map_err(PyValueError::new_err)
}

/// MaxMin diversity picking — select `n` maximally diverse molecules.
///
/// Returns a list of indices into the ``smiles`` list, in selection order.
/// Uses ECFP4 Tanimoto distance.
/// Invalid SMILES are skipped without renumbering the remaining entries.
///
/// ``first`` is the index of the first pick. Without it, the entry with the
/// largest total distance is taken, which compares every pair; with it, the
/// selection takes about ``n * len(smiles)`` comparisons.
///
///     picks = chematic.maxmin_picks(smiles, 100)
///     diverse_set = [smiles[i] for i in picks]
#[pyfunction]
#[pyo3(signature = (smiles, n, first = None))]
fn maxmin_picks(
    py: Python<'_>,
    smiles: Vec<String>,
    n: usize,
    first: Option<usize>,
) -> PyResult<Vec<usize>> {
    let (original_indices, mols) = parse_indexed_smiles(&smiles);
    let first = match first {
        Some(index) => Some(original_indices.binary_search(&index).map_err(|_| {
            PyValueError::new_err(format!("first={index} is not the index of a valid SMILES"))
        })?),
        None => None,
    };
    if n == 0 {
        return Ok(Vec::new());
    }
    let fingerprints = counted_fingerprints(&mols);
    let picks = py.detach(|| {
        let first = first.or_else(|| most_distant(&fingerprints));
        chematic_chem::maxmin_picks_from_by(&fingerprints, n, first, counted_tanimoto)
    });
    Ok(picks
        .into_iter()
        .map(|parsed_index| original_indices[parsed_index])
        .collect())
}

/// Cosine similarity between two ERG feature vectors.
///
/// Both ``a`` and ``b`` must have length 315 (from :meth:`Mol.erg_vec`).
/// Returns a value in [0, 1].
///
///     sim = chematic.cosine_erg_vec(mol1.erg_vec(), mol2.erg_vec())
#[pyfunction]
fn cosine_erg_vec(a: Vec<f64>, b: Vec<f64>) -> PyResult<f64> {
    const LEN: usize = chematic_fp::ERG_VEC_LEN;
    if a.len() != LEN || b.len() != LEN {
        return Err(PyValueError::new_err(format!(
            "erg_vec must have length {LEN}, got {} and {}",
            a.len(),
            b.len()
        )));
    }
    let a_arr: &[f64; LEN] = a.as_slice().try_into().unwrap();
    let b_arr: &[f64; LEN] = b.as_slice().try_into().unwrap();
    Ok(chematic_fp::cosine_erg_vec(a_arr, b_arr))
}

/// Tanimoto similarity between two ERG feature vectors.
///
/// Both ``a`` and ``b`` must have length 315 (from :meth:`Mol.erg_vec`).
/// Returns a value in [0, 1].
///
///     sim = chematic.tanimoto_erg_vec(mol1.erg_vec(), mol2.erg_vec())
#[pyfunction]
fn tanimoto_erg_vec(a: Vec<f64>, b: Vec<f64>) -> PyResult<f64> {
    const LEN: usize = chematic_fp::ERG_VEC_LEN;
    if a.len() != LEN || b.len() != LEN {
        return Err(PyValueError::new_err(format!(
            "erg_vec must have length {LEN}, got {} and {}",
            a.len(),
            b.len()
        )));
    }
    let a_arr: &[f64; LEN] = a.as_slice().try_into().unwrap();
    let b_arr: &[f64; LEN] = b.as_slice().try_into().unwrap();
    Ok(chematic_fp::tanimoto_erg_vec(a_arr, b_arr))
}

/// Find the top-K most similar molecules using a selectable fingerprint type.
///
/// Like :func:`top_k_similar` but lets you choose the fingerprint used for
/// Tanimoto scoring. Supported ``fp`` values:
///
///   - ``"ecfp4"`` (default) — ECFP4, 2048-bit
///   - ``"ecfp6"`` — ECFP6, 2048-bit
///   - ``"ecfp4_chiral"`` — ECFP4 with chirality
///   - ``"fcfp4"`` — FCFP4 feature-based
///   - ``"maccs"`` — 166-bit MACCS keys
///   - ``"topo_path"`` — topological path FP
///
///     results = chematic.top_k_similar_fp("c1ccccc1", smiles_list, k=5, fp="maccs")
///     for idx, score in results:
///         print(smiles_list[idx], score)
///
/// Invalid SMILES are skipped; returned indices refer to ``smiles_list``.
/// An unsupported ``fp`` value raises ``ValueError``.
#[pyfunction]
#[pyo3(signature = (query, smiles, k=10, fp=None))]
fn top_k_similar_fp(
    query: &str,
    smiles: Vec<String>,
    k: usize,
    fp: Option<&str>,
) -> PyResult<Vec<(usize, f64)>> {
    use chematic_fp::search::FpType;
    let fp_name = fp.unwrap_or("ecfp4");
    let fp_type = match fp_name {
        "ecfp4" => FpType::Ecfp4,
        "ecfp6" => FpType::Ecfp6,
        "ecfp4_chiral" => FpType::Ecfp4Chiral,
        "fcfp4" => FpType::Fcfp4,
        "maccs" => FpType::Maccs,
        "topo_path" => FpType::TopoPath,
        _ => {
            return Err(PyValueError::new_err(format!(
                "unsupported fingerprint type {fp_name:?}; expected one of: ecfp4, ecfp6, ecfp4_chiral, fcfp4, maccs, topo_path"
            )));
        }
    };
    let query_mol =
        chematic_smiles::parse(query).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let (original_indices, db) = parse_indexed_smiles(&smiles);
    Ok(remap_scores(
        chematic_fp::search::nearest_neighbors(&query_mol, &db, k, fp_type),
        &original_indices,
    ))
}

/// Find the top-K most similar molecules to a query by ECFP4 Tanimoto.
///
/// More memory-efficient than computing the full similarity matrix for large libraries.
///
/// Returns a list of ``(index, score)`` tuples sorted by descending similarity.
/// Invalid SMILES are silently skipped; returned indices refer to the original list.
///
///     hits = chematic.top_k_similar("c1ccccc1", smiles_library, k=10)
///     for idx, score in hits:
///         print(f"{smiles_library[idx]}: {score:.3f}")
#[pyfunction]
fn top_k_similar(query: &str, smiles: Vec<String>, k: usize) -> PyResult<Vec<(usize, f32)>> {
    let query_mol =
        chematic_smiles::parse(query).map_err(|e| PyValueError::new_err(e.to_string()))?;
    let query_fp = chematic_fp::ecfp4(&query_mol);
    let (original_indices, db) = parse_indexed_smiles(&smiles);
    let db_fps: Vec<chematic_fp::bitvec::BitVec2048> = db.iter().map(chematic_fp::ecfp4).collect();
    Ok(remap_scores(
        chematic_fp::top_k_similar(&query_fp, &db_fps, k),
        &original_indices,
    ))
}

/// Dice similarity between two fingerprint byte arrays.
///
/// Dice = 2 * |A∩B| / (|A| + |B|). Works with the same byte fingerprints as
/// :func:`tanimoto` (ECFP4, ECFP6, MACCS, ERG, pharmacophore, …).
/// Returns a value in [0, 1].
///
///     sim = chematic.dice_similarity(mol1.ecfp4(), mol2.ecfp4())
#[pyfunction]
fn dice_similarity(a: &[u8], b: &[u8]) -> f64 {
    if a.len() != b.len() {
        return 0.0;
    }
    let and_bits: u32 = a
        .iter()
        .zip(b.iter())
        .map(|(x, y)| (x & y).count_ones())
        .sum();
    let a_bits: u32 = a.iter().map(|x| x.count_ones()).sum();
    let b_bits: u32 = b.iter().map(|x| x.count_ones()).sum();
    if a_bits + b_bits == 0 {
        0.0
    } else {
        2.0 * and_bits as f64 / (a_bits + b_bits) as f64
    }
}

/// Tversky similarity between two fingerprint byte arrays.
///
/// Tversky(α, β) = |A∩B| / (α|A\B| + β|B\A| + |A∩B|).
///
/// - α=β=0.5 → Dice similarity
/// - α=β=1.0 → Tanimoto similarity
/// - α=0, β=1 → recall-oriented (sub-structure search bias)
///
///     sim = chematic.tversky_similarity(query.ecfp4(), target.ecfp4(), 0.0, 1.0)
#[pyfunction]
fn tversky_similarity(a: &[u8], b: &[u8], alpha: f64, beta: f64) -> f64 {
    if a.len() != b.len() {
        return 0.0;
    }
    let and_bits: f64 = a
        .iter()
        .zip(b.iter())
        .map(|(x, y)| (x & y).count_ones() as f64)
        .sum();
    let a_not_b: f64 = a
        .iter()
        .zip(b.iter())
        .map(|(x, y)| (x & !y).count_ones() as f64)
        .sum();
    let b_not_a: f64 = a
        .iter()
        .zip(b.iter())
        .map(|(x, y)| (!x & y).count_ones() as f64)
        .sum();
    let denom = alpha * a_not_b + beta * b_not_a + and_bits;
    if denom == 0.0 { 0.0 } else { and_bits / denom }
}

/// Estimate MHFP Tanimoto similarity between two MHFP fingerprints.
///
/// ``a`` and ``b`` must be lists of 128 u64 values as returned by :meth:`Mol.mhfp`.
/// Uses position-wise matching (not bitwise AND/OR).
///
///     sim = chematic.tanimoto_mhfp(mol1.mhfp(), mol2.mhfp())
#[pyfunction]
fn tanimoto_mhfp(a: Vec<u64>, b: Vec<u64>) -> f64 {
    if a.len() != b.len() || a.is_empty() {
        return 0.0;
    }
    let matches = a.iter().zip(b.iter()).filter(|(x, y)| x == y).count();
    matches as f64 / a.len() as f64
}

/// Align ``probe`` coordinates onto ``reference`` using the Kabsch algorithm.
///
/// Both ``probe`` and ``reference`` must be lists of ``[x,y,z]`` lists with
/// the same number of atoms (atom-to-atom correspondence is assumed).
///
/// Returns ``(aligned_coords, rmsd)`` where ``aligned_coords`` is a new
/// ``[[x,y,z], ...]`` list with the probe optimally superposed on reference.
///
///     coords = mol.generate_3d()
///     aligned, rmsd = chematic.align_coords(coords, ref_coords)
#[pyfunction]
fn align_coords(probe: Vec<[f64; 3]>, reference: Vec<[f64; 3]>) -> (Vec<Vec<f64>>, f64) {
    let result = chematic_3d::align_coords(&reference, &probe);
    let aligned = chematic_3d::apply_alignment(&probe, &result);
    let py_coords: Vec<Vec<f64>> = aligned.iter().map(|c| vec![c[0], c[1], c[2]]).collect();
    (py_coords, result.rmsd)
}

/// Compute RMSD between two sets of paired 3D coordinates **without** alignment.
///
/// ``coords_a`` and ``coords_b`` must have the same number of atoms.
/// Returns RMSD in the same units as the input (typically Å).
///
///     rmsd = chematic.rmsd(mol.generate_3d(), ref_coords)
#[pyfunction]
fn rmsd(coords_a: Vec<[f64; 3]>, coords_b: Vec<[f64; 3]>) -> f64 {
    chematic_3d::rmsd_no_align(&coords_a, &coords_b)
}

/// Tanimoto similarity between two molecules using ERG fingerprints.
///
/// Convenience alternative to ``chematic.tanimoto_erg_vec(m1.erg_vec(), m2.erg_vec())``.
/// Both ERG fingerprints are computed internally.
///
///     sim = chematic.tanimoto_erg(mol1, mol2)
#[pyfunction]
fn tanimoto_erg(mol1: &Mol, mol2: &Mol) -> f64 {
    chematic_fp::tanimoto_erg(&mol1.inner, &mol2.inner)
}

/// Compute an M×N Tanimoto similarity matrix from two lists of fingerprint byte arrays.
///
/// Returns a list of M rows, each row containing N Tanimoto scores:
/// ``result[i][j] = Tanimoto(fps_a[i], fps_b[j])``.
/// All fingerprints must have the same byte length (e.g., all from :meth:`Mol.ecfp4`).
/// A length mismatch raises ``ValueError``. Two all-zero fingerprints have
/// similarity 1.0, matching the Rust API's empty-set convention.
///
///     matrix = chematic.tanimoto_matrix(
///         [m.ecfp4() for m in queries],
///         [m.ecfp4() for m in library],
///     )
///     # matrix[i][j] = similarity of query i against library compound j
#[pyfunction]
fn tanimoto_matrix<'py>(
    fps_a: Vec<Bound<'py, PyAny>>,
    fps_b: Vec<Bound<'py, PyAny>>,
) -> PyResult<Vec<Vec<f32>>> {
    let fps_a = fp_list(fps_a, "fps_a")?;
    let fps_b = fp_list(fps_b, "fps_b")?;
    let fps_a: Vec<&[u8]> = fps_a.iter().map(|f| f.as_slice()).collect();
    let fps_b: Vec<&[u8]> = fps_b.iter().map(|f| f.as_slice()).collect();
    let db_counts: Vec<u64> = fps_b.iter().map(|fp| popcount(fp)).collect();
    fps_a
        .iter()
        .enumerate()
        .map(|(query_index, qa)| {
            let qa_count = popcount(qa);
            fps_b
                .iter()
                .zip(db_counts.iter())
                .enumerate()
                .map(|(db_index, (qb, &db_count))| {
                    tanimoto_bytes_with_counts(qa, qb, qa_count, db_count)
                        .map(|score| score as f32)
                        .map_err(|error| {
                            PyValueError::new_err(format!(
                                "fingerprint length mismatch at fps_a[{query_index}] and fps_b[{db_index}]: {error}"
                            ))
                        })
                })
                .collect()
        })
        .collect()
}

/// Compute Tanimoto similarity of one fingerprint against a list of fingerprints.
///
/// All byte arrays must be the same length (e.g., all from :meth:`Mol.ecfp4`).
/// A length mismatch raises ``ValueError``. Two all-zero fingerprints have
/// similarity 1.0, matching the Rust API's empty-set convention.
/// More efficient than repeated :func:`tanimoto` calls for virtual screening.
///
///     db_fps = [mol.ecfp4() for mol in library]
///     scores = chematic.tanimoto_slice(query.ecfp4(), db_fps)
///     top = sorted(enumerate(scores), key=lambda x: -x[1])[:10]
#[pyfunction]
fn tanimoto_slice<'py>(query: &[u8], db: Vec<Bound<'py, PyAny>>) -> PyResult<Vec<f32>> {
    let db = fp_list(db, "db")?;
    let query_popcount = popcount(query);
    db.iter()
        .map(|fp| fp.as_slice())
        .enumerate()
        .map(|(db_index, fp)| {
            tanimoto_bytes_with_counts(query, fp, query_popcount, popcount(fp))
                .map(|score| score as f32)
                .map_err(|error| {
                    PyValueError::new_err(format!(
                        "fingerprint length mismatch at db[{db_index}]: {error}"
                    ))
                })
        })
        .collect()
}

/// Tanimoto similarity between two 3D pharmacophore fingerprints.
///
/// Both ``a`` and ``b`` must be byte arrays from :meth:`Mol.pharmacophore_fp_3d`.
/// Returns a value in [0, 1].
///
///     fp1 = mol1.pharmacophore_fp_3d(coords1)
///     fp2 = mol2.pharmacophore_fp_3d(coords2)
///     sim = chematic.tanimoto_pharmacophore_3d(fp1, fp2)
#[pyfunction]
fn tanimoto_pharmacophore_3d(a: &[u8], b: &[u8]) -> PyResult<f64> {
    tanimoto_bytes(a, b).map_err(|error| PyValueError::new_err(error.to_string()))
}

/// `(pairs, aligned_coords2, rmsd, score)` — see [`o3a_align`].
type O3AAlignReturn = (Vec<(usize, usize)>, Vec<Vec<f64>>, f64, f64);

/// Find an atom correspondence between two molecules (O3A-style) and
/// superpose ``mol2`` onto ``mol1`` using it — unlike :func:`align_coords`,
/// this does not require the atom pairs to already be known.
///
/// Returns ``(pairs, aligned_coords2, rmsd, score)``:
///
/// - ``pairs``: list of ``(mol1_atom_idx, mol2_atom_idx)`` tuples
/// - ``aligned_coords2``: all of ``coords2`` superposed onto ``mol1``'s frame
/// - ``rmsd``: fit RMSD (Å), over the paired atoms only
/// - ``score``: Gaussian overlap score of the paired atoms after alignment
///   (higher means a tighter, more extensive overlap)
///
///     pairs, aligned, rmsd, score = chematic.o3a_align(mol1, coords1, mol2, coords2)
#[pyfunction]
fn o3a_align(
    mol1: &Mol,
    coords1: Vec<[f64; 3]>,
    mol2: &Mol,
    coords2: Vec<[f64; 3]>,
) -> PyResult<O3AAlignReturn> {
    let result = chematic_3d::o3a_align(&mol1.inner, &coords1, &mol2.inner, &coords2)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    let aligned = chematic_3d::apply_alignment(&coords2, &result.alignment);
    let py_coords: Vec<Vec<f64>> = aligned.iter().map(|c| vec![c[0], c[1], c[2]]).collect();
    Ok((result.pairs, py_coords, result.alignment.rmsd, result.score))
}

// ---------------------------------------------------------------------------
// Register
// ---------------------------------------------------------------------------

/// Enrichment factors from binary activity labels in best-to-worst rank order.
///
/// For each fraction f in (0, 1], selects k = ceil(N*f) entries and divides
/// their active rate by the full library's active rate. Preserves fraction
/// order and duplicates; f=1 returns 1. Does not sort scores or resolve ties.
/// Raises ValueError for empty inputs, invalid fractions or no actives.
#[pyfunction]
fn enrichment_factors(ranked_actives: Vec<bool>, fractions: Vec<f64>) -> PyResult<Vec<f64>> {
    chematic_chem::enrichment_factors(&ranked_actives, &fractions)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    crate::shape_similarity::register(m)?;
    register_pyfunctions!(
        m,
        tanimoto,
        enrichment_factors,
        shape_screen,
        rdkit_usr_descriptors,
        tanimoto_map4,
        butina_cluster,
        butina_cluster_distances,
        maxmin_picks,
        cosine_erg_vec,
        tanimoto_erg_vec,
        top_k_similar_fp,
        top_k_similar,
        dice_similarity,
        tversky_similarity,
        tanimoto_mhfp,
        align_coords,
        rmsd,
        tanimoto_erg,
        tanimoto_matrix,
        tanimoto_slice,
        tanimoto_pharmacophore_3d,
        o3a_align,
    )?;
    m.add(
        "PHARMACOPHORE_FP_VERSION",
        chematic_fp::PharmacophoreFpVersion::LATEST.number(),
    )?;
    m.add(
        "RDKIT_DESCRIPTOR_NAMES",
        pyo3::types::PyTuple::new(m.py(), chematic_chem::RDKIT_DESCRIPTOR_NAMES)?,
    )?;
    crate::descriptor_distances::register(m)?;
    crate::sparse_similarity::register(m)
}
