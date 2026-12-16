mod index_snapshot;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

fn parse_fp_type(name: &str) -> PyResult<chematic_fp::FpType> {
    match name {
        "ecfp4" => Ok(chematic_fp::FpType::Ecfp4),
        "rdkit_ecfp4" => Ok(chematic_fp::FpType::RdkitEcfp4),
        "ecfp6" => Ok(chematic_fp::FpType::Ecfp6),
        "ecfp4_chiral" => Ok(chematic_fp::FpType::Ecfp4Chiral),
        "fcfp4" => Ok(chematic_fp::FpType::Fcfp4),
        "maccs" => Ok(chematic_fp::FpType::Maccs),
        "topo_path" => Ok(chematic_fp::FpType::TopoPath),
        _ => Err(PyValueError::new_err(format!(
            "unknown fingerprint type {name:?}; expected ecfp4, rdkit_ecfp4, ecfp6, ecfp4_chiral, fcfp4, maccs, or topo_path"
        ))),
    }
}

// ---------------------------------------------------------------------------
// SimilarityIndex — MinHash LSH index for fast similarity search
// ---------------------------------------------------------------------------

/// A locality-sensitive hashing (LSH) index for fast approximate similarity search.
///
/// Uses MinHash fingerprints (MHFP) with band decomposition to find molecules
/// with Tanimoto similarity ≥ threshold in sub-linear time.
///
/// **RDKit does not have this built-in.** This is a unique chematic feature.
///
/// Example::
///
///     import chematic
///
///     # Build index from a library of SMILES
///     idx = chematic.SimilarityIndex()
///     smiles_db = ["c1ccccc1", "CCO", "CC(=O)O", "c1cccnc1", "c1ccoc1"]
///     for smi in smiles_db:
///         idx.add(smi)
///
///     # Search: find molecules with Tanimoto ≥ 0.5 to the query
///     hits = idx.search("c1ccccc1N", threshold=0.5)
///     # → [(index_in_db, tanimoto_score), ...]
///
///     # Or build in bulk and search:
///     idx2 = chematic.SimilarityIndex.from_smiles(smiles_db)
///     hits = idx2.search("c1ccccc1N", threshold=0.3, k=10)
#[pyclass(name = "SimilarityIndex")]
pub struct PySimilarityIndex {
    inner: chematic_fp::MhfpLshIndex,
    smiles: Vec<String>,
}

#[pymethods]
impl PySimilarityIndex {
    /// Create a new empty index.
    ///
    /// ``num_hashes`` controls the fingerprint length (128 by default).
    /// Higher values improve recall at the cost of memory.
    #[new]
    #[pyo3(signature = (num_hashes = 128))]
    fn new(num_hashes: usize) -> Self {
        PySimilarityIndex {
            inner: chematic_fp::MhfpLshIndex::new(num_hashes),
            smiles: Vec::new(),
        }
    }

    /// Create an index pre-loaded with a list of SMILES strings.
    ///
    ///     idx = chematic.SimilarityIndex.from_smiles(["CCO", "c1ccccc1", ...])
    #[staticmethod]
    fn from_smiles(smiles: Vec<String>) -> PyResult<Self> {
        let mut idx = PySimilarityIndex::new(128);
        for smi in &smiles {
            idx.add(smi.clone())?;
        }
        Ok(idx)
    }

    /// Add one molecule (by SMILES) to the index. Returns its 0-based index.
    ///
    ///     idx = chematic.SimilarityIndex()
    ///     i = idx.add("c1ccccc1")   # → 0
    ///     j = idx.add("CCO")         # → 1
    fn add(&mut self, smiles: String) -> PyResult<usize> {
        let mol =
            chematic_smiles::parse(&smiles).map_err(|e| PyValueError::new_err(e.to_string()))?;
        let fp = chematic_fp::mhfp_128(&mol);
        let idx = self.inner.add(fp);
        self.smiles.push(smiles);
        Ok(idx)
    }

    /// Search for molecules similar to ``query`` (SMILES).
    ///
    /// Args:
    ///     query: SMILES string of the query molecule.
    ///     threshold: Minimum Tanimoto similarity (0.0–1.0). Default: 0.7.
    ///     k: Maximum number of results to return. Default: all matches.
    ///
    /// Returns:
    ///     List of ``(index, similarity)`` pairs, sorted by descending similarity.
    ///
    ///     hits = idx.search("c1ccccc1N", threshold=0.5)
    ///     top_smiles = [smiles_db[i] for i, _ in hits]
    #[pyo3(signature = (query, threshold = 0.7, k = None))]
    fn search(&self, query: &str, threshold: f64, k: Option<usize>) -> PyResult<Vec<(usize, f64)>> {
        let mol =
            chematic_smiles::parse(query).map_err(|e| PyValueError::new_err(e.to_string()))?;
        let fp = chematic_fp::mhfp_128(&mol);
        let mut results = self.inner.query(&fp, threshold);
        if let Some(max_k) = k {
            results.truncate(max_k);
        }
        Ok(results)
    }

    /// Return the SMILES of a molecule by its index in the database.
    fn get_smiles(&self, index: usize) -> PyResult<&str> {
        self.smiles
            .get(index)
            .map(|s| s.as_str())
            .ok_or_else(|| PyValueError::new_err(format!("index {index} out of range")))
    }

    /// Number of molecules in the index.
    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __repr__(&self) -> String {
        format!("SimilarityIndex(n={})", self.inner.len())
    }
}

// ---------------------------------------------------------------------------
// PreparedFingerprintIndex — exact reusable top-k search
// ---------------------------------------------------------------------------

enum PreparedIndexStorage {
    Original(chematic_fp::PreparedFingerprintIndex),
    PopulationSorted(chematic_fp::PopulationSortedFingerprintIndex),
}

impl PreparedIndexStorage {
    fn len(&self) -> usize {
        match self {
            Self::Original(index) => index.len(),
            Self::PopulationSorted(index) => index.len(),
        }
    }

    fn try_search(
        &self,
        query: &chematic_core::Molecule,
        k: usize,
    ) -> Result<Vec<(usize, f64)>, chematic_fp::PreparedFingerprintError> {
        match self {
            Self::Original(index) => index.try_search(query, k),
            Self::PopulationSorted(index) => index.try_search(query, k),
        }
    }

    fn try_search_threshold(
        &self,
        query: &chematic_core::Molecule,
        threshold: f64,
        k: usize,
    ) -> Result<Vec<(usize, f64)>, chematic_fp::PreparedFingerprintError> {
        match self {
            Self::Original(index) => index.try_search_threshold(query, threshold, k),
            Self::PopulationSorted(index) => index.try_search_threshold(query, threshold, k),
        }
    }
}

/// Exact top-k fingerprint search with one-time database preparation.
///
/// Unlike :class:`SimilarityIndex`, this class computes the selected
/// fingerprint for each database molecule once. It is intended for workloads
/// with many queries against a fixed library.
#[pyclass(name = "PreparedFingerprintIndex")]
pub struct PyPreparedFingerprintIndex {
    inner: PreparedIndexStorage,
    original_indices: Vec<usize>,
    smiles: Vec<String>,
    failed_indices: Vec<usize>,
}

#[pymethods]
impl PyPreparedFingerprintIndex {
    /// Build an exact reusable index from SMILES.
    ///
    /// Invalid SMILES or RDKit-compatible preprocessing failures are skipped;
    /// their original positions are available through ``failed_indices()``.
    /// Returned search indices refer to the original input list. ``fp``
    /// defaults to ``"ecfp4"`` and also accepts ``"rdkit_ecfp4"``.
    /// ``population_sorted`` (default ``True``) groups fingerprints by bit
    /// count so that searches skip groups that cannot reach the cutoff. It
    /// adds a one-time reordering at construction; result IDs, scores and
    /// ordering are the same with ``population_sorted=False``.
    #[staticmethod]
    #[pyo3(signature = (smiles, fp = "ecfp4", *, population_sorted = true))]
    fn from_smiles(smiles: Vec<String>, fp: &str, population_sorted: bool) -> PyResult<Self> {
        let fp_type = parse_fp_type(fp)?;
        let mut inner = chematic_fp::PreparedFingerprintIndex::new(&[], fp_type);
        let mut original_indices = Vec::new();
        let mut valid_smiles = Vec::new();
        let mut failed_indices = Vec::new();
        for (index, smi) in smiles.into_iter().enumerate() {
            let Ok(mol) = chematic_smiles::parse(&smi) else {
                failed_indices.push(index);
                continue;
            };
            if inner.try_push(&mol).is_err() {
                failed_indices.push(index);
                continue;
            }
            original_indices.push(index);
            valid_smiles.push(smi);
        }
        let inner = if population_sorted {
            PreparedIndexStorage::PopulationSorted(inner.into_population_sorted())
        } else {
            PreparedIndexStorage::Original(inner)
        };
        Ok(Self {
            inner,
            original_indices,
            smiles: valid_smiles,
            failed_indices,
        })
    }

    /// Save the index and its original input mapping to one checksummed file.
    #[pyo3(signature = (path, *, max_metadata_bytes = 268_435_456))]
    fn save_snapshot(
        &self,
        py: Python<'_>,
        #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
        max_metadata_bytes: usize,
    ) -> PyResult<()> {
        py.detach(|| index_snapshot::save(self, &path, max_metadata_bytes))
    }

    /// Load a snapshot without parsing molecules or recomputing fingerprints.
    #[staticmethod]
    #[pyo3(signature = (path, *, max_entries, max_metadata_bytes = 268_435_456))]
    fn load_snapshot(
        py: Python<'_>,
        #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
        max_entries: usize,
        max_metadata_bytes: usize,
    ) -> PyResult<Self> {
        py.detach(|| index_snapshot::load(&path, max_entries, max_metadata_bytes))
    }

    /// Search the prepared database and return ``(original_index, score)``.
    #[pyo3(signature = (query, k = 10))]
    fn search(&self, query: &str, k: usize) -> PyResult<Vec<(usize, f64)>> {
        let query_mol =
            chematic_smiles::parse(query).map_err(|e| PyValueError::new_err(e.to_string()))?;
        self.inner
            .try_search(&query_mol, k)
            .map_err(|error| PyValueError::new_err(error.to_string()))
            .map(|results| {
                results
                    .into_iter()
                    .map(|(index, score)| (self.original_indices[index], score))
                    .collect()
            })
    }

    /// Search with an inclusive Tanimoto threshold and optional top-k limit.
    /// ``threshold`` must be finite and between 0.0 and 1.0, inclusive.
    #[pyo3(signature = (query, threshold, k = 10))]
    fn search_threshold(
        &self,
        query: &str,
        threshold: f64,
        k: usize,
    ) -> PyResult<Vec<(usize, f64)>> {
        if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            return Err(PyValueError::new_err(
                "threshold must be finite and between 0.0 and 1.0",
            ));
        }
        let query_mol =
            chematic_smiles::parse(query).map_err(|e| PyValueError::new_err(e.to_string()))?;
        self.inner
            .try_search_threshold(&query_mol, threshold, k)
            .map_err(|error| PyValueError::new_err(error.to_string()))
            .map(|results| {
                results
                    .into_iter()
                    .map(|(index, score)| (self.original_indices[index], score))
                    .collect()
            })
    }

    /// Run independent threshold searches, retaining input query order.
    ///
    /// Each entry is ``(smiles, threshold, k)``. IDs refer to the original
    /// database input. Invalid queries or limits reject the complete batch.
    /// Search work runs without the GIL. ``threads`` selects a private Rayon
    /// pool (1 to 64) and defaults to serial execution. Each query uses the same search path
    /// as ``search_threshold`` and the index is scanned separately per query.
    #[pyo3(signature = (queries, *, threads = 1, max_queries = 1024, max_results_per_query = 100_000, max_total_results = 1_000_000))]
    fn search_threshold_batch(
        &self,
        py: Python<'_>,
        queries: Vec<(String, f64, usize)>,
        threads: usize,
        max_queries: usize,
        max_results_per_query: usize,
        max_total_results: usize,
    ) -> PyResult<Vec<Vec<(usize, f64)>>> {
        if threads == 0 || threads > 64 {
            return Err(PyValueError::new_err("threads must be between 1 and 64"));
        }
        if queries.is_empty() || queries.len() > max_queries {
            return Err(PyValueError::new_err("query count outside limit"));
        }
        let mut total = 0usize;
        for (_, threshold, k) in &queries {
            if !threshold.is_finite() || !(0.0..=1.0).contains(threshold) {
                return Err(PyValueError::new_err(
                    "threshold must be finite and between 0.0 and 1.0",
                ));
            }
            if *k > max_results_per_query {
                return Err(PyValueError::new_err("result limit exceeded"));
            }
            total = total
                .checked_add(*k)
                .ok_or_else(|| PyValueError::new_err("total result count overflows"))?;
        }
        if total > max_total_results {
            return Err(PyValueError::new_err("total result limit exceeded"));
        }
        py.detach(|| {
            use rayon::prelude::*;
            let run = |(i, (smiles, threshold, k)): (usize, &(String, f64, usize))| -> PyResult<Vec<(usize, f64)>> {
                let molecule = chematic_smiles::parse(smiles)
                    .map_err(|e| PyValueError::new_err(format!("query {i}: {e}")))?;
                let hits = self.inner.try_search_threshold(&molecule, *threshold, *k)
                    .map_err(|e| PyValueError::new_err(format!("query {i}: {e}")))?;
                Ok(hits.into_iter().map(|(entry, score)| (self.original_indices[entry], score)).collect())
            };
            if threads == 1 {
                return queries.iter().enumerate().map(run).collect();
            }
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build()
                .map_err(|e| PyValueError::new_err(format!("cannot start search threads: {e}")))?;
            // Collect individual results in input order before returning the
            // first error, independent of parallel completion order.
            let results: Vec<PyResult<Vec<(usize, f64)>>> = pool.install(||
                queries.par_iter().enumerate().map(run).collect());
            results.into_iter().collect()
        })
    }

    /// Upper bound after the bit-population screen, not a count of hits.
    /// Requires a population-sorted index and a finite threshold in [0, 1].
    fn population_screen_count(&self, query: &str, threshold: f64) -> PyResult<usize> {
        if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            return Err(PyValueError::new_err(
                "threshold must be finite and between 0.0 and 1.0",
            ));
        }
        let PreparedIndexStorage::PopulationSorted(index) = &self.inner else {
            return Err(PyValueError::new_err(
                "population_screen_count requires population_sorted=True",
            ));
        };
        let mol =
            chematic_smiles::parse(query).map_err(|e| PyValueError::new_err(e.to_string()))?;
        index
            .try_population_screen_count(&mol, threshold)
            .map_err(|e| PyValueError::new_err(e.to_string()))?
            .ok_or_else(|| PyValueError::new_err("invalid threshold"))
    }

    /// Return the valid SMILES stored by the index, in compact index order.
    fn get_smiles(&self, index: usize) -> PyResult<&str> {
        self.smiles
            .get(index)
            .map(String::as_str)
            .ok_or_else(|| PyValueError::new_err(format!("index {index} out of range")))
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Return original input positions rejected during parsing or fingerprint
    /// preprocessing. The list is stable and sorted by input order.
    fn failed_indices(&self) -> Vec<usize> {
        self.failed_indices.clone()
    }

    fn __repr__(&self) -> String {
        format!("PreparedFingerprintIndex(n={})", self.inner.len())
    }
}

// ---------------------------------------------------------------------------
// Register
// ---------------------------------------------------------------------------

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySimilarityIndex>()?;
    m.add_class::<PyPreparedFingerprintIndex>()?;
    Ok(())
}
