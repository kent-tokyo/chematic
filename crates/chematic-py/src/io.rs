use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::sync::Arc;

use crate::Mol;

mod dataset;
mod dataset_batch;
mod dataset_selector;
mod forward_sdf;
mod reader_pool;
mod sdf_ahead;
mod sdf_validate;
mod smiles_table;
mod tdt;
mod traj_records;
mod xyz_arrays;
mod xyz_batch;
use dataset::PySdfDataset;
use smiles_table::{PySmilesMolSupplier, PySmilesWriter, parse_delimiter};
use tdt::{PyTdtMolSupplier, PyTdtWriter};
use xyz_arrays::{_iter_extxyz_arrays, ExtxyzArrayIter};
use xyz_batch::{XyzBatchIter, iter_extxyz_batched, iter_xyz_batched};

// ---------------------------------------------------------------------------
// PySdfRecord — one entry from an SDF file
// ---------------------------------------------------------------------------

/// One record from an SDF file: a molecule, its name, and SD data properties.
///
///     for rec in chematic.iter_sdf("compounds.sdf"):
///         print(rec.smiles, rec.name)
///         print(rec.properties())          # dict of SD fields
///         activity = rec.get("Activity")   # None if not present
#[pyclass(name = "SdfRecord")]
pub struct PySdfRecord {
    #[pyo3(get)]
    pub(crate) mol: Mol,
    #[pyo3(get)]
    pub name: String,
    pub props: std::collections::HashMap<String, String>,
    pub stereo_diagnostics: Vec<chematic_perception::StereoDiagnostic>,
    pub ez_diagnostics: Vec<chematic_perception::EzDirectionDiagnostic>,
}

impl PySdfRecord {
    fn ogb_graph(&self, remove_hs: bool) -> PyResult<chematic_smiles::OgbGraphFeatures> {
        let mut graph =
            chematic_smiles::ogb_graph_features_with_options(&self.mol.inner, remove_hs)
                .map_err(|error| pyo3::exceptions::PyValueError::new_err(error.to_string()))?;
        for diagnostic in &self.ez_diagnostics {
            if diagnostic.reason
                != chematic_perception::EzDirectionRejectionReason::ExplicitlyUnspecified
            {
                continue;
            }
            let index = diagnostic.bond.0 as usize;
            let bond = self.mol.inner.bond(diagnostic.bond);
            let Some(&[source, destination]) = graph.edge_index.get(index * 2) else {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "SDF bond indices changed during OGB conversion",
                ));
            };
            if source != i64::from(bond.atom1.0) || destination != i64::from(bond.atom2.0) {
                return Err(pyo3::exceptions::PyValueError::new_err(
                    "SDF bond indices changed during OGB conversion",
                ));
            }
            graph.edge_feat[index * 2][1] = 5; // OGB STEREOANY
            graph.edge_feat[index * 2 + 1][1] = 5;
        }
        Ok(graph)
    }
}

#[pymethods]
impl PySdfRecord {
    /// OGB graph including the SDF record's explicit unknown double-bond stereo.
    #[pyo3(signature = (remove_hs=true))]
    fn ogb_graph_features<'py>(
        &self,
        py: Python<'py>,
        remove_hs: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        crate::mol_methods::ogb::numpy_ogb_graph_dict(py, self.ogb_graph(remove_hs)?)
    }

    /// Benchmark hook: the same graph before NumPy allocation.
    #[pyo3(signature = (remove_hs=true))]
    fn _ogb_graph_features_raw<'py>(
        &self,
        py: Python<'py>,
        remove_hs: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        crate::mol_methods::ogb::raw_ogb_graph_dict(py, self.ogb_graph(remove_hs)?)
    }

    /// Canonical SMILES of the molecule.
    #[getter]
    fn smiles(&self) -> String {
        chematic_smiles::canonical_smiles(&self.mol.inner)
    }

    /// Return all SD data fields as a Python dict.
    fn properties<'py>(&self, py: Python<'py>) -> Bound<'py, PyDict> {
        crate::binding_helpers::properties_dict(py, &self.props)
    }

    /// Get one SD property by name, returning ``None`` if not present.
    fn get(&self, key: &str) -> Option<&str> {
        self.props.get(key).map(|s| s.as_str())
    }

    /// Rejected wedge/hash stereocenters for this record.
    ///
    /// A list of ``{"atom_idx": int, "reason": str}`` dicts -- see
    /// :func:`from_mol_block_with_diagnostics` for the reason vocabulary.
    /// Empty unless a wedge/hash bond was present at some center and got
    /// rejected.
    fn stereo_diagnostics<'py>(&self, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        crate::formats::stereo_diagnostics_to_py(py, &self.stereo_diagnostics)
    }

    fn __repr__(&self) -> String {
        format!(
            "SdfRecord(smiles='{}', name={:?}, n_props={})",
            chematic_smiles::canonical_smiles(&self.mol.inner),
            self.name,
            self.props.len()
        )
    }
}

// ---------------------------------------------------------------------------
// SdfIterStr — lazy Python iterator over pre-collected SDF records
// ---------------------------------------------------------------------------

/// Iterator returned by ``iter_sdf`` and ``iter_sdf_str``.
///
/// Records are parsed eagerly on creation and yielded lazily.
/// Invalid records are silently skipped.
#[pyclass]
pub struct SdfIter {
    records: std::vec::IntoIter<PySdfRecord>,
}

#[pymethods]
impl SdfIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self) -> Option<PySdfRecord> {
        self.records.next()
    }

    fn __len__(&self) -> usize {
        self.records.len()
    }
}

fn parse_to_iter(content: &str) -> SdfIter {
    let records: Vec<PySdfRecord> = chematic_mol::SdfRecordReader::new(content)
        .filter_map(|r| r.ok())
        .map(|rec| PySdfRecord {
            mol: Mol {
                num_rings_cache: Default::default(),
                inner: Arc::new(rec.mol),
                props: Default::default(),
            },
            name: rec.meta.name,
            props: rec.properties,
            stereo_diagnostics: rec.stereo_diagnostics,
            ez_diagnostics: rec.ez_diagnostics,
        })
        .collect();
    SdfIter {
        records: records.into_iter(),
    }
}

pub(crate) fn py_sdf_record(rec: chematic_mol::SdfRecord) -> PySdfRecord {
    PySdfRecord {
        mol: Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(rec.mol),
            props: Default::default(),
        },
        name: rec.meta.name,
        props: rec.properties,
        stereo_diagnostics: rec.stereo_diagnostics,
        ez_diagnostics: rec.ez_diagnostics,
    }
}

fn sdf_dataset_error(error: chematic_mol::MolParseError) -> PyErr {
    match error {
        chematic_mol::MolParseError::Io(message) => pyo3::exceptions::PyIOError::new_err(message),
        error @ chematic_mol::MolParseError::ResourceLimit { .. } => crate::errors::input_error(
            "resource_limit",
            "sdf_resource_limit",
            "sdf",
            error.to_string(),
        ),
        error => crate::errors::malformed("sdf", error.to_string()),
    }
}

fn dataset_index(index: isize, len: usize) -> PyResult<usize> {
    let len = isize::try_from(len).unwrap_or(isize::MAX);
    let normalized = if index < 0 {
        len.checked_add(index)
    } else {
        Some(index)
    };
    normalized
        .filter(|&index| index >= 0 && index < len)
        .map(|index| index as usize)
        .ok_or_else(|| pyo3::exceptions::PyIndexError::new_err("SDF record index out of range"))
}

/// Metadata collected while indexing an SDF file, without parsing the graph.
#[pyclass(name = "SdfRecordMetadata", frozen)]
pub struct PySdfRecordMetadata {
    #[pyo3(get)]
    index: usize,
    #[pyo3(get)]
    byte_offset: u64,
    #[pyo3(get)]
    byte_len: usize,
    #[pyo3(get)]
    title: String,
}

impl From<&chematic_mol::SdfRecordMetadata> for PySdfRecordMetadata {
    fn from(metadata: &chematic_mol::SdfRecordMetadata) -> Self {
        Self {
            index: metadata.index,
            byte_offset: metadata.byte_offset,
            byte_len: metadata.byte_len,
            title: metadata.title.clone(),
        }
    }
}

// ---------------------------------------------------------------------------
// Public functions
// ---------------------------------------------------------------------------

/// Iterate over molecules in an SDF file by file path (streaming).
///
/// Reads one MOL block at a time — suitable for large SDF files where loading
/// the entire content into memory is undesirable.  Invalid records are silently
/// skipped.  IO errors raise ``IOError``.
///
///     for rec in chematic.iter_sdf("chembl.sdf"):
///         print(rec.smiles, rec.get("pChEMBL Value"))
///
///     # Build a Pandas DataFrame:
///     import pandas as pd
///     rows = [{"smiles": r.smiles, **r.properties()} for r in chematic.iter_sdf("data.sdf")]
///     df = pd.DataFrame(rows)
///
/// .. note::
///     Unlike previous versions, this iterator does not support ``len()``
///     because the total record count is not known until the file is fully read.
///     Use ``iter_sdf_str`` if you need ``len()`` on an in-memory string.
///
/// Records are parsed ahead on several threads (``RAYON_NUM_THREADS`` sets how
/// many) and returned in file order.
#[pyfunction]
pub fn iter_sdf(
    #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
) -> PyResult<SdfFileIter> {
    let file = std::fs::File::open(&path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("{}: {e}", path.display())))?;
    Ok(SdfFileIter {
        inner: sdf_ahead::SdfReadAhead::new(chematic_mol::SdfFileReader::new(
            std::io::BufReader::new(file),
        )),
    })
}

/// Stream SDF records with their source positions and parse errors.
///
/// Records are parsed ahead on several threads, as by ``iter_sdf``.
///
/// Yields ``(index, record, error)`` for every non-empty record. Exactly one
/// of ``record`` and ``error`` is non-None. A malformed record does not stop
/// later records. Opening the file can raise ``IOError``; read errors are
/// yielded in place and end the stream.
/// ``compression`` is ``plain`` (default), ``gzip`` or ``auto``. Auto detects
/// gzip magic independently for each input, ignoring its filename. Gzip
/// members can be concatenated; limits count decoded bytes. Auto header-probe
/// failures raise ``IOError`` at construction. Consume to EOF to check trailers.
#[pyfunction]
#[pyo3(signature = (path, *, compression="plain", max_input_bytes=None, max_record_bytes=None, max_line_bytes=None, max_records=None))]
pub fn iter_sdf_checked(
    #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
    compression: &str,
    max_input_bytes: Option<usize>,
    max_record_bytes: Option<usize>,
    max_line_bytes: Option<usize>,
    max_records: Option<usize>,
) -> PyResult<SdfCheckedIter> {
    let reader = checked_sdf_reader(
        &path,
        compression,
        [
            max_input_bytes,
            max_record_bytes,
            max_line_bytes,
            max_records,
        ],
    )?;
    Ok(SdfCheckedIter {
        inner: sdf_ahead::SdfReadAhead::new(reader),
        next_index: 0,
    })
}

pub(crate) type CheckedSdfReader =
    chematic_mol::SdfFileReader<chematic_mol::SdfInput<std::fs::File>>;

/// Open `path` as `iter_sdf_checked` does. `limits` are `max_input_bytes`,
/// `max_record_bytes`, `max_line_bytes` and `max_records`, in that order.
pub(crate) fn checked_sdf_reader(
    path: &std::path::Path,
    compression: &str,
    limits: [Option<usize>; 4],
) -> PyResult<CheckedSdfReader> {
    let [
        max_input_bytes,
        max_record_bytes,
        max_line_bytes,
        max_records,
    ] = limits;
    let compression = match compression {
        "plain" => chematic_mol::SdfCompression::Plain,
        "gzip" => chematic_mol::SdfCompression::Gzip,
        "auto" => chematic_mol::SdfCompression::Auto,
        _ => {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "compression must be plain, gzip or auto",
            ));
        }
    };
    let mut limits = chematic_mol::SdfParseLimits::default();
    for (name, supplied, field) in [
        (
            "max_input_bytes",
            max_input_bytes,
            &mut limits.max_input_bytes,
        ),
        (
            "max_record_bytes",
            max_record_bytes,
            &mut limits.max_record_bytes,
        ),
        ("max_line_bytes", max_line_bytes, &mut limits.max_line_bytes),
        ("max_records", max_records, &mut limits.max_records),
    ] {
        if let Some(value) = supplied {
            if value == 0 {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "{name} must be greater than zero"
                )));
            }
            *field = value;
        }
    }
    let file = std::fs::File::open(path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("{}: {e}", path.display())))?;
    let input = chematic_mol::SdfInput::new(file, compression)
        .map_err(|error| pyo3::exceptions::PyIOError::new_err(error.to_string()))?;
    Ok(chematic_mol::SdfFileReader::with_limits(input, limits))
}

/// Iterate over batches of SDF records from a file (streaming).
///
/// Yields lists of up to ``batch_size`` SDF records.  Suitable for pipelining
/// SDF parsing with bulk computations:
///
///     for batch in chematic.iter_sdf_batched("large.sdf", batch_size=1000):
///         smiles = [r.smiles for r in batch]
///         descs = chematic.bulk.descriptors(smiles)
///
///     stream = chematic.iter_sdf_batched("large.sdf", batch_size=1000)
///     batch = next(stream, None)
///     stream.cancel()                 # stop before reading another batch
///     print(stream.manifest_json())    # deterministic progress/status JSON
#[pyfunction]
#[pyo3(signature = (path, batch_size=1000))]
pub fn iter_sdf_batched(
    #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
    batch_size: usize,
) -> PyResult<SdfBatchIter> {
    if batch_size == 0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "batch_size must be greater than zero",
        ));
    }
    const MAX_BATCH_SIZE: usize = 10_000;
    if batch_size > MAX_BATCH_SIZE {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "batch_size exceeds maximum ({MAX_BATCH_SIZE})"
        )));
    }
    let file = std::fs::File::open(&path)
        .map_err(|e| pyo3::exceptions::PyIOError::new_err(format!("{}: {e}", path.display())))?;
    Ok(SdfBatchIter {
        inner: sdf_ahead::SdfReadAhead::new(chematic_mol::SdfFileReader::new(
            std::io::BufReader::new(file),
        )),
        batch_size,
        cancelled: false,
        exhausted: false,
        records_emitted: 0,
        batches_emitted: 0,
        records_seen: 0,
        rejected_records: 0,
    })
}

/// Iterate over molecules in an SDF string.
///
///     sdf_text = open("compounds.sdf").read()
///     for rec in chematic.iter_sdf_str(sdf_text):
///         print(rec.smiles, rec.properties())
#[pyfunction]
pub fn iter_sdf_str(content: &str) -> SdfIter {
    parse_to_iter(content)
}

// ---------------------------------------------------------------------------
// SdfFileIter — true streaming iterator backed by a file
// ---------------------------------------------------------------------------

/// Streaming SDF iterator that reads one record at a time from disk.
///
/// Unlike ``SdfIter`` (which loads the entire file into memory), this iterator
/// reads one MOL block at a time and is suitable for large SDF files.
/// Invalid records are silently skipped.  IO errors are raised as Python
/// ``IOError``.
///
/// Does **not** support ``len()`` because the total record count is unknown
/// until the file is fully read.
#[pyclass]
pub struct SdfFileIter {
    inner: sdf_ahead::SdfReadAhead<std::io::BufReader<std::fs::File>>,
}

/// Streaming SDF iterator which preserves rejected record positions.
#[pyclass]
pub struct SdfCheckedIter {
    inner: sdf_ahead::SdfReadAhead<chematic_mol::SdfInput<std::fs::File>>,
    next_index: usize,
}

pub(crate) type CheckedSdfItem = (usize, Option<PySdfRecord>, Option<String>);

#[pymethods]
impl SdfCheckedIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<CheckedSdfItem>> {
        let Some(result) = self.inner.next(py) else {
            return Ok(None);
        };
        let index = self.next_index;
        self.next_index += 1;
        match result {
            Ok(record) => Ok(Some((index, Some(py_sdf_record(record)), None))),
            Err(error) => Ok(Some((index, None, Some(error.to_string())))),
        }
    }
}

#[pymethods]
impl SdfFileIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<PySdfRecord>> {
        loop {
            match self.inner.next(py) {
                None => return Ok(None),
                Some(Ok(rec)) => {
                    return Ok(Some(PySdfRecord {
                        mol: Mol {
                            num_rings_cache: Default::default(),
                            inner: Arc::new(rec.mol),
                            props: Default::default(),
                        },
                        name: rec.meta.name,
                        props: rec.properties,
                        stereo_diagnostics: rec.stereo_diagnostics,
                        ez_diagnostics: rec.ez_diagnostics,
                    }));
                }
                Some(Err(chematic_mol::MolParseError::Io(msg))) => {
                    return Err(pyo3::exceptions::PyIOError::new_err(msg));
                }
                Some(Err(_)) => {
                    // Parse error → skip malformed record, continue
                    continue;
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// SdfBatchIter — streaming batch iterator
// ---------------------------------------------------------------------------

/// Streaming SDF iterator that yields batches (lists) of SDF records.
///
/// Useful for pipelining SDF parsing with bulk descriptor computation:
///
///     for batch in chematic.iter_sdf_batched("large.sdf", batch_size=1000):
///         smiles = [r.smiles for r in batch]
///         descs = chematic.bulk.descriptors(smiles)
#[pyclass]
pub struct SdfBatchIter {
    inner: sdf_ahead::SdfReadAhead<std::io::BufReader<std::fs::File>>,
    batch_size: usize,
    cancelled: bool,
    exhausted: bool,
    records_emitted: usize,
    batches_emitted: usize,
    records_seen: usize,
    rejected_records: usize,
}

#[pymethods]
impl SdfBatchIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    /// Stop reading at the next iterator boundary.
    ///
    /// Dropping the iterator also stops reading, but this explicit method lets
    /// a producer communicate cancellation to a consumer before it releases
    /// the iterator and makes the state visible through ``manifest_json``.
    fn cancel(&mut self) {
        self.cancelled = true;
    }

    /// Return a deterministic JSON progress manifest for this stream.
    fn manifest_json(&self) -> String {
        let status = if self.cancelled {
            "cancelled"
        } else if self.exhausted {
            "complete"
        } else {
            "running"
        };
        serde_json::json!({
            "schema_version": 1,
            "status": status,
            "batch_size": self.batch_size,
            "records_seen": self.records_seen,
            "records_emitted": self.records_emitted,
            "rejected_records": self.rejected_records,
            "batches_emitted": self.batches_emitted,
        })
        .to_string()
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<Vec<PySdfRecord>>> {
        if self.cancelled || self.exhausted {
            return Ok(None);
        }
        let mut batch = Vec::with_capacity(self.batch_size);
        loop {
            if batch.len() >= self.batch_size {
                break;
            }
            match self.inner.next(py) {
                None => {
                    self.exhausted = true;
                    break;
                }
                Some(Ok(rec)) => {
                    self.records_seen += 1;
                    batch.push(PySdfRecord {
                        mol: Mol {
                            num_rings_cache: Default::default(),
                            inner: Arc::new(rec.mol),
                            props: Default::default(),
                        },
                        name: rec.meta.name,
                        props: rec.properties,
                        stereo_diagnostics: rec.stereo_diagnostics,
                        ez_diagnostics: rec.ez_diagnostics,
                    });
                }
                Some(Err(chematic_mol::MolParseError::Io(msg))) => {
                    self.records_seen += 1;
                    return Err(pyo3::exceptions::PyIOError::new_err(msg));
                }
                Some(Err(_)) => {
                    self.records_seen += 1;
                    self.rejected_records += 1;
                    continue;
                }
            }
        }
        if batch.is_empty() {
            Ok(None)
        } else {
            self.records_emitted += batch.len();
            self.batches_emitted += 1;
            Ok(Some(batch))
        }
    }
}

// ---------------------------------------------------------------------------
// SDMolSupplier — RDKit-compatible streaming SDF reader
// ---------------------------------------------------------------------------

/// Streaming SDF reader that yields ``Mol`` objects with SD properties attached.
///
/// RDKit-compatible API:
///
///     sup = chematic.SDMolSupplier("compounds.sdf")
///     for mol in sup:
///         if mol is None:
///             continue          # malformed record (strict_parsing=False only)
///         print(mol.smiles, mol.GetProp("Activity"))
///
/// ``sanitize`` and ``remove_hs`` are accepted for API compatibility but are no-ops.
///
/// Stereochemistry is read from wedge bonds and 3D coordinates, as RDKit does.
/// ``perceiveStereo=False`` skips that work and returns the molecular graph and
/// SD properties only, which is much faster: V2000 wedge and coordinate
/// stereochemistry is then absent from the molecules.
#[pyclass(name = "SDMolSupplier")]
pub struct SdMolSupplier {
    inner: sdf_ahead::SdfReadAhead<std::io::BufReader<std::fs::File>>,
    strict_parsing: bool,
}

#[pymethods]
impl SdMolSupplier {
    #[new]
    #[allow(non_snake_case)]
    #[pyo3(signature = (path, sanitize=true, removeHs=true, strictParsing=true, *, perceiveStereo=true))]
    fn new(
        #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
        sanitize: bool,
        removeHs: bool,
        strictParsing: bool,
        perceiveStereo: bool,
    ) -> PyResult<Self> {
        let _ = (sanitize, removeHs); // accepted, no-op
        let file = std::fs::File::open(&path).map_err(|e| {
            pyo3::exceptions::PyIOError::new_err(format!("{}: {e}", path.display()))
        })?;
        let reader = std::io::BufReader::new(file);
        Ok(SdMolSupplier {
            inner: sdf_ahead::SdfReadAhead::new(if perceiveStereo {
                chematic_mol::SdfFileReader::new(reader)
            } else {
                chematic_mol::SdfFileReader::fast(reader)
            }),
            strict_parsing: strictParsing,
        })
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self, py: Python<'_>) -> PyResult<Option<pyo3::Py<pyo3::PyAny>>> {
        match self.inner.next(py) {
            None => Ok(None),
            Some(Ok(rec)) => {
                let mut props = rec.properties;
                if !rec.meta.name.is_empty() {
                    props.insert("_Name".to_string(), rec.meta.name);
                }
                let mol = Mol {
                    num_rings_cache: Default::default(),
                    inner: std::sync::Arc::new(rec.mol),
                    props: props.into(),
                };
                Ok(Some(pyo3::Py::new(py, mol)?.into_any()))
            }
            Some(Err(chematic_mol::MolParseError::Io(msg))) => {
                Err(pyo3::exceptions::PyIOError::new_err(msg))
            }
            Some(Err(_)) => {
                if self.strict_parsing {
                    return Err(pyo3::exceptions::PyValueError::new_err(
                        "malformed SDF record",
                    ));
                }
                Ok(Some(py.None()))
            }
        }
    }
}

// ---------------------------------------------------------------------------
// SDWriter — RDKit-compatible SDF writer
// ---------------------------------------------------------------------------

/// Streaming SDF writer that writes ``Mol`` objects with their SD properties.
///
///     with chematic.SDWriter("output.sdf") as w:
///         mol = chematic.from_smiles("c1ccccc1")
///         mol.SetProp("Activity", "7.2")
///         w.write(mol)
///
/// 2D coordinates are computed automatically. The ``_Name`` property, if set,
/// is written into the MOL header line; other ``_``-prefixed properties are
/// omitted from the SD block.
#[pyclass(name = "SDWriter")]
pub struct SdWriter {
    writer: Option<std::io::BufWriter<std::fs::File>>,
    record_buffer: String,
    props_filter: Option<Vec<String>>,
    force_v3000: bool,
    compute_2d: bool,
}

#[pymethods]
impl SdWriter {
    #[new]
    #[pyo3(signature = (path, compute2d=true))]
    fn new(
        #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
        compute2d: bool,
    ) -> PyResult<Self> {
        let file = std::fs::File::create(&path).map_err(|e| {
            pyo3::exceptions::PyIOError::new_err(format!("{}: {e}", path.display()))
        })?;
        Ok(SdWriter {
            writer: Some(std::io::BufWriter::new(file)),
            record_buffer: String::new(),
            props_filter: None,
            force_v3000: false,
            compute_2d: compute2d,
        })
    }

    fn write(&mut self, mol: &Mol) -> PyResult<()> {
        use std::io::Write as _;
        let w = self
            .writer
            .as_mut()
            .ok_or_else(|| pyo3::exceptions::PyValueError::new_err("SDWriter is already closed"))?;
        let coords: Vec<(f64, f64)> = if self.compute_2d && self.force_v3000 {
            // Å with y up, and the stereo depiction when there is stereo
            // (depiction-unit coordinates here wrote 40 Å bonds and lost
            // E/Z geometry).
            chematic_mol::stereo_depiction::mol_block_coords(&mol.inner)
        } else {
            Vec::new()
        };
        let name = mol.props.get("_Name").cloned().unwrap_or_default();
        let meta = chematic_mol::MolMetadata {
            name,
            comment: String::new(),
            ..Default::default()
        };
        let filtered_props = self.props_filter.as_ref().map(|keys| {
            keys.iter()
                .filter_map(|k| mol.props.get(k).map(|v| (k.clone(), v.clone())))
                .collect()
        });
        let props = filtered_props.as_ref().unwrap_or(&mol.props);
        if self.force_v3000 {
            self.record_buffer =
                chematic_mol::write_sdf_record_v3000(&mol.inner, &meta, &coords, props);
        } else if self.compute_2d {
            // The same layout and "either" marking as `Mol.to_mol_block`.
            chematic_mol::write_laid_out_sdf_record_into(
                &mut self.record_buffer,
                &mol.inner,
                &meta,
                props,
            );
        } else {
            chematic_mol::mol2000::write_sdf_record_into(
                &mut self.record_buffer,
                &mol.inner,
                &meta,
                &coords,
                props,
            );
        }
        w.write_all(self.record_buffer.as_bytes())
            .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))
    }

    /// Restrict which SD properties are written. Pass ``None`` to reset (write all).
    #[pyo3(name = "SetProps")]
    fn set_props(&mut self, props: Vec<String>) {
        self.props_filter = Some(props);
    }

    /// No-op: chematic always writes aromatic SMILES internally.
    #[pyo3(name = "SetKekulize")]
    fn set_kekulize(&mut self, _val: bool) {}

    /// Enable or disable automatic 2D coordinate generation.
    ///
    /// The default is `True` for compatibility. Set it to `False` when the
    /// caller only needs graph serialization and does not want depiction
    /// layout work on every record.
    #[pyo3(name = "SetCompute2D")]
    fn set_compute_2d(&mut self, val: bool) {
        self.compute_2d = val;
    }

    /// When ``True``, subsequent ``write()`` calls emit MOL V3000 (Extended
    /// Ctab) blocks instead of V2000 — required for molecules with more
    /// than 999 atoms or bonds.
    #[pyo3(name = "SetForceV3000")]
    fn set_force_v3000(&mut self, val: bool) {
        self.force_v3000 = val;
    }

    /// Flush buffered data to disk.
    fn flush(&mut self) -> PyResult<()> {
        use std::io::Write as _;
        if let Some(w) = self.writer.as_mut() {
            w.flush()
                .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
        }
        Ok(())
    }

    fn close(&mut self) {
        self.writer.take();
    }

    fn __enter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    #[allow(unused_variables)]
    fn __exit__(
        &mut self,
        exc_type: Option<&pyo3::Bound<'_, pyo3::PyAny>>,
        exc_val: Option<&pyo3::Bound<'_, pyo3::PyAny>>,
        exc_tb: Option<&pyo3::Bound<'_, pyo3::PyAny>>,
    ) -> bool {
        self.close();
        false
    }
}

/// Parse a single SMILES-table record, retaining its original header.
#[pyfunction]
fn _supplier_smiles_record(
    py: Python<'_>,
    bytes: Vec<u8>,
    delimiter: String,
    smiles_column: usize,
    name_column: i64,
    title_line: bool,
) -> PyResult<Py<PyAny>> {
    let options = chematic_mol::SmilesReaderOptions {
        delimiter: parse_delimiter(&delimiter)?,
        smiles_column,
        name_column: if name_column < 0 {
            None
        } else {
            Some(name_column as usize)
        },
        title_line,
        strict_parsing: false,
        ..Default::default()
    };
    let mut reader = chematic_mol::SmilesRecordReader::new(std::io::Cursor::new(bytes), options);
    match reader.next() {
        Some(Ok(record)) => supplier_record_to_python(py, record),
        Some(Err(chematic_mol::SmilesTableError::Io(message))) => {
            Err(pyo3::exceptions::PyIOError::new_err(message))
        }
        _ => Ok(py.None()),
    }
}

/// Parse a single TDT record with the streaming reader's settings.
#[pyfunction]
fn _supplier_tdt_record(
    py: Python<'_>,
    bytes: Vec<u8>,
    name_record: String,
) -> PyResult<Py<PyAny>> {
    let options = chematic_mol::TdtReaderOptions {
        name_tag: (!name_record.is_empty()).then_some(name_record),
        read_2d: false,
        read_3d: false,
        strict_parsing: false,
        ..Default::default()
    };
    let mut reader = chematic_mol::TdtRecordReader::new(std::io::Cursor::new(bytes), options);
    match reader.next() {
        Some(Ok(record)) => supplier_record_to_python(py, record),
        Some(Err(chematic_mol::TdtError::Io(message))) => {
            Err(pyo3::exceptions::PyIOError::new_err(message))
        }
        _ => Ok(py.None()),
    }
}

fn supplier_record_to_python(
    py: Python<'_>,
    record: chematic_mol::MoleculeRecord,
) -> PyResult<Py<PyAny>> {
    let mut props: std::collections::HashMap<String, String> =
        record.properties.into_iter().collect();
    if !record.name.is_empty() {
        props.insert("_Name".to_owned(), record.name);
    }
    Ok(Py::new(
        py,
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(record.mol),
            props: props.into(),
        },
    )?
    .into_any())
}

// ---------------------------------------------------------------------------
// Register
// ---------------------------------------------------------------------------

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_classes(m)?;
    register_functions(m)
}

fn register_classes(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PySdfRecord>()?;
    m.add_class::<PySdfRecordMetadata>()?;
    m.add_class::<PySdfDataset>()?;
    dataset_batch::register(m)?;
    sdf_validate::register(m)?;
    reader_pool::register_fork_hooks(m)?;
    m.add_class::<SdfIter>()?;
    m.add_class::<SdfFileIter>()?;
    m.add_class::<SdfCheckedIter>()?;
    m.add_class::<SdfBatchIter>()?;
    m.add_class::<XyzBatchIter>()?;
    m.add_class::<ExtxyzArrayIter>()?;
    m.add_class::<traj_records::TrajRecords>()?;
    m.add_class::<SdMolSupplier>()?;
    m.add_class::<forward_sdf::ForwardSdMolSupplier>()?;
    m.add_class::<SdWriter>()?;
    m.add_class::<PySmilesMolSupplier>()?;
    m.add_class::<PySmilesWriter>()?;
    m.add_class::<PyTdtMolSupplier>()?;
    m.add_class::<PyTdtWriter>()?;
    Ok(())
}

fn register_functions(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_supplier_smiles_record, m)?)?;
    m.add_function(wrap_pyfunction!(_supplier_tdt_record, m)?)?;
    m.add_function(wrap_pyfunction!(iter_sdf, m)?)?;
    m.add_function(wrap_pyfunction!(iter_sdf_checked, m)?)?;
    m.add_function(wrap_pyfunction!(iter_sdf_str, m)?)?;
    m.add_function(wrap_pyfunction!(iter_sdf_batched, m)?)?;
    m.add_function(wrap_pyfunction!(iter_xyz_batched, m)?)?;
    m.add_function(wrap_pyfunction!(iter_extxyz_batched, m)?)?;
    m.add_function(wrap_pyfunction!(_iter_extxyz_arrays, m)?)?;
    Ok(())
}
