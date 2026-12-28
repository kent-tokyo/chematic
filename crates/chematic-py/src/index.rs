mod compact_strings;
mod dedup_smiles;
mod index_snapshot;
mod lazy_smiles;
mod mapped_scan;

use compact_strings::CompactStrings;
use lazy_smiles::SmilesStorage;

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
    smiles: CompactStrings,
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
            smiles: CompactStrings::default(),
        }
    }

    /// Create an index pre-loaded with a list of SMILES strings.
    ///
    ///     idx = chematic.SimilarityIndex.from_smiles(["CCO", "c1ccccc1", ...])
    #[staticmethod]
    fn from_smiles(smiles: Vec<String>) -> PyResult<Self> {
        let mut idx = PySimilarityIndex::new(128);
        for smi in smiles {
            idx.add(smi)?;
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
        self.smiles.push(&smiles);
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
/// Rows read from Python per block while building a prepared index.
const FROM_SMILES_BLOCK: usize = 16_384;

/// Parse and fingerprint one block, in input order; `None` marks a row the
/// index skips (unparsable SMILES or a failed fingerprint profile).
fn prepare_block(
    rows: &[String],
    fp_type: chematic_fp::FpType,
    pool: Option<&rayon::ThreadPool>,
) -> Vec<Option<chematic_fp::PreparedFingerprint>> {
    use rayon::prelude::*;
    let prepare = |row: &String| {
        let mol = chematic_smiles::parse(row).ok()?;
        chematic_fp::PreparedFingerprint::try_new(&mol, fp_type).ok()
    };
    match pool {
        Some(pool) => pool.install(|| rows.par_iter().map(prepare).collect()),
        None => rows.iter().map(prepare).collect(),
    }
}

fn input_row_id(row: usize) -> PyResult<u32> {
    u32::try_from(row).map_err(|_| PyValueError::new_err("too many input rows for one index"))
}

/// Store a validated input-row mapping, dropping it when it is the identity.
fn compact_row_ids(original: Vec<usize>, failed: &[usize]) -> PyResult<Vec<u32>> {
    if failed.is_empty() {
        return Ok(Vec::new());
    }
    original.into_iter().map(input_row_id).collect()
}

impl PyPreparedFingerprintIndex {
    fn input_row(&self, entry: usize) -> usize {
        self.original_indices
            .get(entry)
            .map_or(entry, |&row| row as usize)
    }

    /// The full mapping, as the legacy CHPYIDX1 metadata stores it.
    fn input_rows(&self) -> Vec<usize> {
        (0..self.inner.len())
            .map(|entry| self.input_row(entry))
            .collect()
    }
}

#[pyclass(name = "PreparedFingerprintIndex")]
pub struct PyPreparedFingerprintIndex {
    inner: PreparedIndexStorage,
    /// Input row of each entry; empty when no row was rejected, because
    /// entry `i` then came from input row `i`.
    original_indices: Vec<u32>,
    smiles: SmilesStorage,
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
    /// ``threads`` (1 to 64, default 1) computes fingerprints on a private
    /// pool; the index is the same for every thread count. Construction runs
    /// without the GIL and reads the input in blocks, so it never holds a
    /// second full copy of the SMILES list.
    #[staticmethod]
    #[pyo3(signature = (smiles, fp = "ecfp4", *, population_sorted = true, threads = 1))]
    fn from_smiles(
        py: Python<'_>,
        smiles: &Bound<'_, PyAny>,
        fp: &str,
        population_sorted: bool,
        threads: usize,
    ) -> PyResult<Self> {
        if smiles.is_instance_of::<pyo3::types::PyString>() {
            return Err(pyo3::exceptions::PyTypeError::new_err(
                "Can't extract `str` to `Vec`",
            ));
        }
        if threads == 0 || threads > 64 {
            return Err(PyValueError::new_err("threads must be between 1 and 64"));
        }
        let fp_type = parse_fp_type(fp)?;
        let pool = if threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .map_err(|e| {
                        PyValueError::new_err(format!("cannot start index threads: {e}"))
                    })?,
            )
        } else {
            None
        };
        let mut inner = chematic_fp::PreparedFingerprintIndex::new(&[], fp_type);
        let mut original_indices = Vec::new();
        let mut valid_smiles = CompactStrings::default();
        let mut failed_indices = Vec::new();
        if let Ok(rows) = smiles.len() {
            // Exact capacity: growing the 256-byte-per-entry storage by
            // doubling would briefly hold two copies of the index.
            inner.reserve(rows);
        }
        let mut rows = smiles.try_iter()?;
        let mut block: Vec<String> = Vec::with_capacity(FROM_SMILES_BLOCK);
        let mut next_index = 0usize;
        loop {
            block.clear();
            for row in rows.by_ref().take(FROM_SMILES_BLOCK) {
                block.push(row?.extract::<String>()?);
            }
            if block.is_empty() {
                break;
            }
            let prepared = py.detach(|| prepare_block(&block, fp_type, pool.as_ref()));
            for (row, fingerprint) in block.iter().zip(prepared) {
                match fingerprint {
                    Some(fingerprint) => {
                        inner.push_prepared(fingerprint);
                        if !failed_indices.is_empty() {
                            original_indices.push(input_row_id(next_index)?);
                        }
                        valid_smiles.push(row);
                    }
                    None => {
                        if failed_indices.is_empty() {
                            // First rejected row: entries so far are 0..len.
                            for row in 0..inner.len() {
                                original_indices.push(input_row_id(row)?);
                            }
                        }
                        failed_indices.push(next_index);
                    }
                }
                next_index += 1;
            }
        }
        original_indices.shrink_to_fit();
        valid_smiles.shrink_to_fit();
        let inner = py.detach(|| {
            if population_sorted {
                PreparedIndexStorage::PopulationSorted(inner.into_population_sorted())
            } else {
                PreparedIndexStorage::Original(inner)
            }
        });
        Ok(Self {
            inner,
            original_indices,
            smiles: SmilesStorage::Ready(valid_smiles),
            failed_indices,
        })
    }

    /// Save the index and its original input mapping to one checksummed file.
    /// By default, use compressed fingerprints and separately stored SMILES.
    /// Set portable=False for the legacy version-bound CHPYIDX1 format.
    /// SMILES are verified and loaded on first access after restoration.
    /// With portable=True, deduplicate_smiles=True stores repeated SMILES in
    /// a dictionary. Portable snapshots use the CHPYIDX4 envelope, which
    /// chematic 1.3.13 and earlier cannot open.
    #[pyo3(signature = (path, *, max_metadata_bytes = 268_435_456, portable = true, deduplicate_smiles = false))]
    fn save_snapshot(
        &self,
        py: Python<'_>,
        #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
        max_metadata_bytes: usize,
        portable: bool,
        deduplicate_smiles: bool,
    ) -> PyResult<()> {
        if deduplicate_smiles && !portable {
            return Err(PyValueError::new_err(
                "deduplicate_smiles requires portable=True",
            ));
        }
        py.detach(|| {
            index_snapshot::save(
                self,
                &path,
                max_metadata_bytes,
                portable,
                deduplicate_smiles,
            )
        })
    }

    /// Load a snapshot without parsing molecules or recomputing fingerprints.
    /// Set verify_smiles=True to verify and cache all SMILES metadata immediately.
    /// This uses additional memory and avoids expanding deduplicated rows.
    #[staticmethod]
    #[pyo3(signature = (path, *, max_entries, max_metadata_bytes = 268_435_456, verify_smiles = false))]
    fn load_snapshot(
        py: Python<'_>,
        #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
        max_entries: usize,
        max_metadata_bytes: usize,
        verify_smiles: bool,
    ) -> PyResult<Self> {
        py.detach(|| {
            let index = index_snapshot::load(&path, max_entries, max_metadata_bytes)?;
            if verify_smiles {
                index.smiles.verify()?;
            }
            Ok(index)
        })
    }

    /// Inspect declared snapshot metadata without validating file checksums.
    /// A compatible header does not guarantee that loading will succeed.
    #[staticmethod]
    #[pyo3(signature = (path, *, max_metadata_bytes = 268_435_456))]
    fn inspect_snapshot<'py>(
        py: Python<'py>,
        #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
        max_metadata_bytes: usize,
    ) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
        let (envelope, header) =
            py.detach(|| index_snapshot::inspect(&path, max_metadata_bytes))?;
        let profile = match header.profile {
            chematic_fp::FpType::Ecfp4 => "ecfp4",
            chematic_fp::FpType::Ecfp6 => "ecfp6",
            chematic_fp::FpType::Ecfp4Chiral => "ecfp4_chiral",
            chematic_fp::FpType::Fcfp4 => "fcfp4",
            chematic_fp::FpType::Maccs => "maccs",
            chematic_fp::FpType::TopoPath => "topo_path",
            chematic_fp::FpType::RdkitEcfp4 => "rdkit_ecfp4",
        };
        let result = pyo3::types::PyDict::new(py);
        result.set_item("envelope_version", envelope)?;
        result.set_item("fingerprint_format_version", header.format_version)?;
        result.set_item("producer_version", header.producer_version)?;
        result.set_item("fingerprint_profile", profile)?;
        result.set_item("algorithm_epoch", header.algorithm_epoch)?;
        result.set_item("entries", header.entries)?;
        result.set_item("version_compatible", header.version_compatible)?;
        result.set_item("checksum_verified", false)?;
        Ok(result)
    }

    /// Recompute and compare all fingerprints before migrating an old Python snapshot.
    /// The destination must not exist. Returns the source producer version.
    #[staticmethod]
    #[pyo3(signature = (source, destination, *, max_entries, max_metadata_bytes = 268_435_456))]
    fn migrate_legacy_snapshot(
        py: Python<'_>,
        #[pyo3(from_py_with=crate::filesystem::path)] source: std::path::PathBuf,
        #[pyo3(from_py_with=crate::filesystem::path)] destination: std::path::PathBuf,
        max_entries: usize,
        max_metadata_bytes: usize,
    ) -> PyResult<String> {
        py.detach(|| {
            index_snapshot::migrate_legacy(&source, &destination, max_entries, max_metadata_bytes)
        })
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
                    .map(|(index, score)| (self.input_row(index), score))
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
                    .map(|(index, score)| (self.input_row(index), score))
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
                Ok(hits.into_iter().map(|(entry, score)| (self.input_row(entry), score)).collect())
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
            .get(index)?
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

/// The version of the bits the named fingerprint produces now.
///
/// Store it next to saved fingerprints: fingerprints with different versions
/// must not be compared. Names are those of the ``Mol`` methods.
#[pyfunction]
fn fingerprint_version(name: &str) -> PyResult<u32> {
    chematic_fp::fingerprint_version(name).ok_or_else(|| {
        pyo3::exceptions::PyValueError::new_err(format!("unknown fingerprint name: {name}"))
    })
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(fingerprint_version, m)?)?;
    m.add_class::<PySimilarityIndex>()?;
    m.add_class::<PyPreparedFingerprintIndex>()?;
    mapped_scan::register(m)?;
    Ok(())
}
