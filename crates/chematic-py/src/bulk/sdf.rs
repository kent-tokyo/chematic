//! Parallel SDF reading: records are framed in file order on one thread and
//! parsed on several, so the result equals ``list(iter_sdf_checked(...))``.

use crate::io::{CheckedSdfItem, CheckedSdfReader, checked_sdf_reader, py_sdf_record};
use chematic_mol::{MolParseError, SdfRawRecord, SdfRecord};
use pyo3::prelude::*;
use rayon::prelude::*;

/// Raw records framed per parallel round; bounds the unparsed text held.
const READ_SDF_CHUNK: usize = 4096;

type ParsedItem = Result<SdfRecord, String>;

fn frame_chunk(reader: &mut CheckedSdfReader) -> Vec<Result<SdfRawRecord, MolParseError>> {
    let mut chunk = Vec::with_capacity(READ_SDF_CHUNK);
    while chunk.len() < READ_SDF_CHUNK {
        match reader.next_raw() {
            Some(item) => chunk.push(item),
            None => break,
        }
    }
    chunk
}

fn parse_item(item: &Result<SdfRawRecord, MolParseError>) -> ParsedItem {
    match item {
        Ok(raw) => raw.parse().map_err(|error| error.to_string()),
        Err(error) => Err(error.to_string()),
    }
}

/// Read and parse a whole SDF file on several threads.
///
/// Returns ``(index, record, error)`` tuples exactly as
/// ``list(chematic.iter_sdf_checked(path, ...))`` does, with the same
/// ``compression`` and limit arguments: one tuple per non-empty record, with
/// exactly one of ``record`` and ``error`` set; a read or resource-limit error
/// is the last tuple. Records are framed in file order and parsed with the
/// GIL released; ``n_threads=None`` uses all cores, ``n_threads=1`` one
/// thread. The whole result is held in memory: stream large files with
/// ``bulk.iter_sdf``, ``iter_sdf_checked`` or ``iter_sdf_batched`` instead.
#[pyfunction]
#[pyo3(signature = (path, *, compression="plain", max_input_bytes=None, max_record_bytes=None, max_line_bytes=None, max_records=None, n_threads=None))]
#[allow(clippy::too_many_arguments)]
pub fn read_sdf(
    py: Python<'_>,
    #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
    compression: &str,
    max_input_bytes: Option<usize>,
    max_record_bytes: Option<usize>,
    max_line_bytes: Option<usize>,
    max_records: Option<usize>,
    n_threads: Option<usize>,
) -> PyResult<Vec<CheckedSdfItem>> {
    let mut reader = checked_sdf_reader(
        &path,
        compression,
        [
            max_input_bytes,
            max_record_bytes,
            max_line_bytes,
            max_records,
        ],
    )?;
    let serial = matches!(n_threads, Some(0 | 1));
    let pool = if serial || n_threads.is_none() {
        None
    } else {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n_threads.unwrap_or(1))
                .build()
                .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?,
        )
    };
    let mut out = Vec::new();
    loop {
        let parsed: Vec<ParsedItem> = py.detach(|| {
            let chunk = frame_chunk(&mut reader);
            if serial {
                chunk.iter().map(parse_item).collect()
            } else if let Some(pool) = &pool {
                pool.install(|| chunk.par_iter().map(parse_item).collect())
            } else {
                chunk.par_iter().map(parse_item).collect()
            }
        });
        if parsed.is_empty() {
            return Ok(out);
        }
        out.reserve(parsed.len());
        for item in parsed {
            let index = out.len();
            out.push(match item {
                Ok(record) => (index, Some(py_sdf_record(record)), None),
                Err(error) => (index, None, Some(error)),
            });
        }
    }
}

/// A bounded-batch SDF reader. Each yielded list contains checked records in
/// input order. Framing and parallel parsing run with the GIL released.
#[pyclass]
pub struct ParallelSdfBatchIter {
    reader: Option<CheckedSdfReader>,
    batch_size: usize,
    max_batch_bytes: usize,
    pending: Option<Result<SdfRawRecord, MolParseError>>,
    next_index: usize,
    serial: bool,
    pool: Option<rayon::ThreadPool>,
}

#[pymethods]
impl ParallelSdfBatchIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    /// Close the file early and discard any buffered record. Safe to call twice.
    fn close(&mut self) {
        self.pending = None;
        self.reader = None;
        self.pool = None;
    }

    /// Use a context manager to close the reader even if iteration stops early.
    fn __enter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __exit__(
        &mut self,
        _exc_type: Option<&Bound<'_, PyAny>>,
        _exc_val: Option<&Bound<'_, PyAny>>,
        _exc_tb: Option<&Bound<'_, PyAny>>,
    ) -> bool {
        self.close();
        false
    }

    #[getter]
    fn closed(&self) -> bool {
        self.reader.is_none()
    }

    fn __next__(&mut self, py: Python<'_>) -> Option<Vec<CheckedSdfItem>> {
        self.reader.as_ref()?;
        let parsed: Vec<ParsedItem> = py.detach(|| {
            let mut chunk = Vec::with_capacity(self.batch_size);
            let mut bytes = 0usize;
            while chunk.len() < self.batch_size {
                let item = self
                    .pending
                    .take()
                    .or_else(|| self.reader.as_mut().and_then(|r| r.next_raw()));
                let Some(item) = item else { break };
                let size = item.as_ref().map_or(0, SdfRawRecord::len_bytes);
                if !chunk.is_empty() && bytes.saturating_add(size) > self.max_batch_bytes {
                    self.pending = Some(item);
                    break;
                }
                bytes = bytes.saturating_add(size);
                chunk.push(item);
            }
            if self.serial {
                chunk.iter().map(parse_item).collect()
            } else if let Some(pool) = &self.pool {
                pool.install(|| chunk.par_iter().map(parse_item).collect())
            } else {
                chunk.par_iter().map(parse_item).collect()
            }
        });
        if parsed.is_empty() {
            self.close();
            return None;
        }
        Some(
            parsed
                .into_iter()
                .map(|item| {
                    let index = self.next_index;
                    self.next_index += 1;
                    match item {
                        Ok(record) => (index, Some(py_sdf_record(record)), None),
                        Err(error) => (index, None, Some(error)),
                    }
                })
                .collect(),
        )
    }
}

/// Stream checked SDF records in input-order batches, parsing each batch in parallel.
/// Each tuple is `(index, record, error)`, as in `iter_sdf_checked`. The maximum
/// batch size is 4096 records. The byte budget limits framed records per batch;
/// a single larger record is returned alone, and one look-ahead record may be
/// held. Parsed molecules and Python results use additional memory. The reader's
/// default input and record-count limits still apply; pass larger explicit limits
/// for larger datasets. Consuming to EOF checks gzip trailer errors.
#[pyfunction]
#[pyo3(signature = (path, *, batch_size=1024, max_batch_bytes=67108864, compression="plain", max_input_bytes=None, max_record_bytes=None, max_line_bytes=None, max_records=None, n_threads=None))]
#[allow(clippy::too_many_arguments)]
pub fn iter_sdf(
    #[pyo3(from_py_with=crate::filesystem::path)] path: std::path::PathBuf,
    batch_size: usize,
    max_batch_bytes: usize,
    compression: &str,
    max_input_bytes: Option<usize>,
    max_record_bytes: Option<usize>,
    max_line_bytes: Option<usize>,
    max_records: Option<usize>,
    n_threads: Option<usize>,
) -> PyResult<ParallelSdfBatchIter> {
    if !(1..=READ_SDF_CHUNK).contains(&batch_size) {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "batch_size must be between 1 and 4096",
        ));
    }
    if max_batch_bytes == 0 {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "max_batch_bytes must be greater than zero",
        ));
    }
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
    let serial = matches!(n_threads, Some(0 | 1));
    let pool = if serial || n_threads.is_none() {
        None
    } else {
        Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(n_threads.unwrap_or(1))
                .build()
                .map_err(|e| pyo3::exceptions::PyRuntimeError::new_err(e.to_string()))?,
        )
    };
    Ok(ParallelSdfBatchIter {
        reader: Some(reader),
        batch_size,
        max_batch_bytes,
        pending: None,
        next_index: 0,
        serial,
        pool,
    })
}
