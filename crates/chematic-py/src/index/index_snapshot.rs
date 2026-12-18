//! Checksummed file envelope for the Python index and its input mapping.
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::Path;

use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use super::lazy_smiles::SmilesStorage;
use super::{CompactStrings, PreparedIndexStorage, PyPreparedFingerprintIndex};
#[path = "index_snapshot2.rs"]
mod split;

const MAGIC: &[u8; 8] = b"CHPYIDX1";

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Metadata {
    original_indices: Vec<usize>,
    failed_indices: Vec<usize>,
    smiles: CompactStrings,
    population_sorted: bool,
}

/// The same JSON as [`Metadata`], borrowed from the index so saving does not
/// copy the SMILES and ID lists.
#[derive(Serialize)]
struct MetadataRef<'a> {
    original_indices: &'a [usize],
    failed_indices: &'a [usize],
    smiles: &'a CompactStrings,
    population_sorted: bool,
}

fn ioerr(e: io::Error) -> PyErr {
    PyIOError::new_err(e.to_string())
}
fn invalid(message: &str) -> PyErr {
    PyValueError::new_err(message.to_string())
}

pub(super) fn save(
    index: &PyPreparedFingerprintIndex,
    path: &Path,
    limit: usize,
    portable: bool,
) -> PyResult<()> {
    if portable {
        return split::save(index, path, limit);
    }
    let metadata = MetadataRef {
        original_indices: &index.original_indices,
        failed_indices: &index.failed_indices,
        smiles: index.smiles.rows()?,
        population_sorted: matches!(index.inner, PreparedIndexStorage::PopulationSorted(_)),
    };
    let metadata = serde_json::to_vec(&metadata).map_err(|e| invalid(&e.to_string()))?;
    if metadata.len() > limit {
        return Err(invalid("index metadata exceeds max_metadata_bytes"));
    }
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut tmp = tempfile::NamedTempFile::new_in(parent).map_err(ioerr)?;
    let file = tmp.as_file_mut();
    file.write_all(MAGIC).map_err(ioerr)?;
    file.write_all(&(metadata.len() as u64).to_le_bytes())
        .map_err(ioerr)?;
    file.write_all(&metadata).map_err(ioerr)?;
    let size_position = file.stream_position().map_err(ioerr)?;
    file.write_all(&0u64.to_le_bytes()).map_err(ioerr)?;
    let start = file.stream_position().map_err(ioerr)?;
    {
        let mut out = io::BufWriter::new(&mut *file);
        match (&index.inner, portable) {
            (PreparedIndexStorage::Original(inner), false) => inner.write_snapshot(&mut out),
            (PreparedIndexStorage::PopulationSorted(inner), false) => {
                inner.write_snapshot(&mut out)
            }
            (PreparedIndexStorage::Original(inner), true) => {
                inner.write_portable_snapshot(&mut out)
            }
            (PreparedIndexStorage::PopulationSorted(inner), true) => {
                inner.write_portable_snapshot(&mut out)
            }
        }
        .map_err(ioerr)?;
        out.flush().map_err(ioerr)?;
    }
    let end = file.stream_position().map_err(ioerr)?;
    file.seek(SeekFrom::Start(size_position)).map_err(ioerr)?;
    file.write_all(&(end - start).to_le_bytes())
        .map_err(ioerr)?;
    file.seek(SeekFrom::Start(0)).map_err(ioerr)?;
    let digest = hash_prefix(file, end).map_err(ioerr)?;
    file.write_all(&digest).map_err(ioerr)?;
    file.sync_all().map_err(ioerr)?;
    tmp.persist(path).map_err(|e| ioerr(e.error))?;
    Ok(())
}

fn hash_prefix(file: &mut std::fs::File, bytes: u64) -> io::Result<[u8; 32]> {
    let mut hash = Sha256::new();
    let mut reader = file.take(bytes);
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hash.update(&buf[..n]);
    }
    if reader.limit() != 0 {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "snapshot truncated",
        ));
    }
    Ok(hash.finalize().into())
}

fn read_u64(file: &mut std::fs::File) -> io::Result<u64> {
    let mut bytes = [0; 8];
    file.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

fn valid_mapping_parts(original: &[usize], failed: &[usize], count: usize) -> bool {
    if original.len() != count {
        return false;
    }
    let Some(total) = count.checked_add(failed.len()) else {
        return false;
    };
    let (mut good, mut bad) = (
        original.iter().copied().peekable(),
        failed.iter().copied().peekable(),
    );
    for expected in 0..total {
        if good.peek() == Some(&expected) {
            good.next();
        } else if bad.peek() == Some(&expected) {
            bad.next();
        } else {
            return false;
        }
    }
    good.next().is_none() && bad.next().is_none()
}

fn read_verified_metadata(
    file: &mut std::fs::File,
    payload_len: u64,
    meta_len: u64,
) -> PyResult<Metadata> {
    file.seek(SeekFrom::Start(0)).map_err(ioerr)?;
    let actual = hash_prefix(file, payload_len).map_err(ioerr)?;
    let mut expected = [0u8; 32];
    file.read_exact(&mut expected).map_err(ioerr)?;
    if actual != expected {
        return Err(invalid("index snapshot checksum mismatch"));
    }
    file.seek(SeekFrom::Start(16)).map_err(ioerr)?;
    let meta_len = usize::try_from(meta_len).map_err(|_| invalid("metadata length too large"))?;
    let mut meta = vec![0; meta_len];
    file.read_exact(&mut meta).map_err(ioerr)?;
    serde_json::from_slice(&meta).map_err(|e| invalid(&e.to_string()))
}

pub(super) fn load(
    path: &Path,
    max_entries: usize,
    max_metadata_bytes: usize,
) -> PyResult<PyPreparedFingerprintIndex> {
    let mut file = std::fs::File::open(path).map_err(ioerr)?;
    let file_len = file.metadata().map_err(ioerr)?.len();
    let mut magic = [0u8; 8];
    file.read_exact(&mut magic).map_err(ioerr)?;
    if &magic == split::MAGIC {
        return split::load(file, file_len, max_entries, max_metadata_bytes);
    }
    if &magic != MAGIC {
        return Err(invalid("invalid Python index snapshot magic"));
    }
    let meta_len = read_u64(&mut file).map_err(ioerr)?;
    if meta_len > max_metadata_bytes as u64 {
        return Err(invalid("index metadata exceeds max_metadata_bytes"));
    }
    let snapshot_len_pos = 16u64
        .checked_add(meta_len)
        .ok_or_else(|| invalid("metadata size overflow"))?;
    if snapshot_len_pos
        .checked_add(40)
        .is_none_or(|n| n > file_len)
    {
        return Err(invalid("truncated index snapshot"));
    }
    file.seek(SeekFrom::Start(snapshot_len_pos))
        .map_err(ioerr)?;
    let snapshot_len = read_u64(&mut file).map_err(ioerr)?;
    let max_snapshot = (max_entries as u64)
        .checked_mul(257)
        .and_then(|n| n.checked_add(309))
        .ok_or_else(|| invalid("max_entries is too large"))?;
    if snapshot_len > max_snapshot {
        return Err(invalid("index snapshot exceeds max_entries"));
    }
    let payload_len = snapshot_len_pos
        .checked_add(8)
        .and_then(|n| n.checked_add(snapshot_len))
        .ok_or_else(|| invalid("snapshot size overflow"))?;
    if payload_len.checked_add(32) != Some(file_len) {
        return Err(invalid("index snapshot length mismatch"));
    }
    let metadata = read_verified_metadata(&mut file, payload_len, meta_len)?;
    file.seek(SeekFrom::Start(snapshot_len_pos + 8))
        .map_err(ioerr)?;
    let index =
        chematic_fp::PreparedFingerprintIndex::read_snapshot(file.take(snapshot_len), max_entries)
            .map_err(ioerr)?;
    if metadata.smiles.len() != index.len()
        || !valid_mapping_parts(
            &metadata.original_indices,
            &metadata.failed_indices,
            index.len(),
        )
    {
        return Err(invalid("invalid original-index mapping"));
    }
    let inner = if metadata.population_sorted {
        PreparedIndexStorage::PopulationSorted(index.into_population_sorted())
    } else {
        PreparedIndexStorage::Original(index)
    };
    Ok(PyPreparedFingerprintIndex {
        inner,
        original_indices: metadata.original_indices,
        smiles: SmilesStorage::Ready(metadata.smiles),
        failed_indices: metadata.failed_indices,
    })
}
