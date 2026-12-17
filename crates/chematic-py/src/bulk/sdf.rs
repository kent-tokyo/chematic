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
/// ``iter_sdf_checked`` or ``iter_sdf_batched`` instead.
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
