//! Split Python snapshot with separately verified, lazily loaded SMILES.
use super::*;
use std::fs::File;
use std::sync::{Mutex, OnceLock};

/// Written now: CHFPIDX3 fingerprints, and no row mapping when nothing was
/// rejected. CHPYIDX2 and CHPYIDX3 (deduplicated SMILES) are still read.
const MAGIC: &[u8; 8] = b"CHPYIDX4";
const V2_MAGIC: &[u8; 8] = b"CHPYIDX2";
const V3_MAGIC: &[u8; 8] = b"CHPYIDX3";

pub(super) fn envelope_version(magic: &[u8; 8]) -> Option<u8> {
    match magic {
        V2_MAGIC => Some(2),
        V3_MAGIC => Some(3),
        MAGIC => Some(4),
        _ => None,
    }
}

fn write_smiles<W: Write>(
    out: &mut W,
    rows: &CompactStrings,
    dictionary: Option<&super::super::dedup_smiles::Dictionary<'_>>,
) -> io::Result<()> {
    match dictionary {
        Some(dictionary) => dictionary.write(out),
        None => serde_json::to_writer(out, rows).map_err(io::Error::other),
    }
}

struct HashingReader<'a, R> {
    inner: R,
    hash: &'a mut Sha256,
}
impl<R: Read> Read for HashingReader<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.hash.update(&buf[..n]);
        Ok(n)
    }
}

/// Hash and count serialized SMILES without buffering a second copy.
struct LimitedHashWriter<W> {
    inner: W,
    hash: Sha256,
    bytes: usize,
    limit: usize,
}
impl<W: Write> Write for LimitedHashWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let size = self
            .bytes
            .checked_add(buf.len())
            .filter(|n| *n <= self.limit)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "index metadata exceeds max_metadata_bytes",
                )
            })?;
        self.inner.write_all(buf)?;
        self.hash.update(buf);
        self.bytes = size;
        Ok(buf.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Metadata2 {
    original_indices: Vec<usize>,
    failed_indices: Vec<usize>,
    population_sorted: bool,
    smiles_bytes: usize,
    smiles_digest: [u8; 32],
    /// CHPYIDX4 only; earlier envelopes say this in their magic.
    #[serde(default)]
    deduplicated_smiles: Option<bool>,
}

#[derive(Serialize)]
struct MetadataRef2<'a> {
    original_indices: &'a [u32],
    failed_indices: &'a [usize],
    population_sorted: bool,
    smiles_bytes: usize,
    smiles_digest: [u8; 32],
    deduplicated_smiles: bool,
}

pub(super) fn save(
    index: &PyPreparedFingerprintIndex,
    path: &Path,
    limit: usize,
    no_clobber: bool,
    deduplicate_smiles: bool,
) -> PyResult<()> {
    // Reuse a verified lazy dictionary for a same-format save. Other format
    // conversions still serialize from the complete row sequence.
    let reusable = if deduplicate_smiles {
        index.smiles.reusable_dictionary(limit)?
    } else {
        None
    };
    let smiles = if reusable.is_some() {
        None
    } else {
        Some(index.smiles.rows()?)
    };
    let dictionary = match (deduplicate_smiles, smiles) {
        (true, Some(rows)) => Some(
            super::super::dedup_smiles::Dictionary::build(rows, limit).map_err(|e| invalid(&e))?,
        ),
        _ => None,
    };
    let (smiles_bytes, smiles_digest) = if let Some(metadata) = reusable {
        metadata
    } else {
        let mut measure = LimitedHashWriter {
            inner: io::sink(),
            hash: Sha256::new(),
            bytes: 0,
            limit,
        };
        write_smiles(
            &mut measure,
            smiles.expect("rows required"),
            dictionary.as_ref(),
        )
        .map_err(|e| invalid(&e.to_string()))?;
        (measure.bytes, measure.hash.finalize().into())
    };
    let metadata = MetadataRef2 {
        original_indices: &index.original_indices,
        failed_indices: &index.failed_indices,
        population_sorted: matches!(index.inner, PreparedIndexStorage::PopulationSorted(_)),
        smiles_bytes,
        smiles_digest,
        deduplicated_smiles: deduplicate_smiles,
    };
    let metadata = serde_json::to_vec(&metadata).map_err(|e| invalid(&e.to_string()))?;
    if metadata
        .len()
        .checked_add(smiles_bytes)
        .is_none_or(|size| size > limit)
    {
        return Err(invalid("index metadata exceeds max_metadata_bytes"));
    }
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut tmp = tempfile::NamedTempFile::new_in(parent).map_err(ioerr)?;
    let file = tmp.as_file_mut();
    write_snapshot_prefix(file, &index.inner, &metadata)?;
    {
        let out = io::BufWriter::new(&mut *file);
        let mut checked = LimitedHashWriter {
            inner: out,
            hash: Sha256::new(),
            bytes: 0,
            limit: smiles_bytes,
        };
        if reusable.is_some() {
            index.smiles.copy_encoded(&mut checked)
        } else {
            write_smiles(
                &mut checked,
                smiles.expect("rows required"),
                dictionary.as_ref(),
            )
        }
        .map_err(|e| invalid(&e.to_string()))?;
        checked.flush().map_err(ioerr)?;
        if checked.bytes != smiles_bytes || checked.hash.finalize().as_slice() != smiles_digest {
            return Err(invalid("SMILES metadata changed while saving"));
        }
    }
    file.sync_all().map_err(ioerr)?;
    if no_clobber {
        tmp.persist_noclobber(path).map_err(|e| ioerr(e.error))?;
    } else {
        tmp.persist(path).map_err(|e| ioerr(e.error))?;
    }
    Ok(())
}

fn write_snapshot_prefix(
    file: &mut File,
    index: &PreparedIndexStorage,
    metadata: &[u8],
) -> PyResult<()> {
    file.write_all(MAGIC).map_err(ioerr)?;
    file.write_all(&(metadata.len() as u64).to_le_bytes())
        .map_err(ioerr)?;
    file.write_all(metadata).map_err(ioerr)?;
    let size_position = file.stream_position().map_err(ioerr)?;
    file.write_all(&0u64.to_le_bytes()).map_err(ioerr)?;
    let start = file.stream_position().map_err(ioerr)?;
    {
        let mut out = io::BufWriter::new(&mut *file);
        match index {
            PreparedIndexStorage::Original(inner) => inner.write_compact_snapshot(&mut out),
            PreparedIndexStorage::PopulationSorted(inner) => inner.write_compact_snapshot(&mut out),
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
    Ok(())
}

/// Parse the metadata and say whether the SMILES section is a dictionary.
fn parse_metadata(meta: &[u8], magic: &[u8; 8]) -> PyResult<(Metadata2, bool)> {
    let metadata: Metadata2 = serde_json::from_slice(meta).map_err(|e| invalid(&e.to_string()))?;
    if (magic == MAGIC) != metadata.deduplicated_smiles.is_some() {
        return Err(invalid("invalid snapshot metadata fields"));
    }
    let deduplicated = metadata.deduplicated_smiles.unwrap_or(magic == V3_MAGIC);
    Ok((metadata, deduplicated))
}

/// Check the input-row mapping against the loaded fingerprints.
fn row_ids(
    original: Vec<usize>,
    failed: &[usize],
    magic: &[u8; 8],
    count: usize,
) -> PyResult<Vec<u32>> {
    // CHPYIDX4 omits the mapping when no row was rejected.
    let omitted = magic == MAGIC && original.is_empty() && failed.is_empty();
    if !omitted && !valid_mapping_parts(&original, failed, count) {
        return Err(invalid("invalid original-index mapping"));
    }
    super::super::compact_row_ids(original, failed)
}

// `file` is positioned just after the magic. A separate digest allows search
// to begin without reading SMILES; the SMILES section is checked on first use.
pub(super) fn load(
    mut file: File,
    file_len: u64,
    max_entries: usize,
    limit: usize,
    magic: [u8; 8],
) -> PyResult<PyPreparedFingerprintIndex> {
    let meta_len = read_u64(&mut file).map_err(ioerr)?;
    if meta_len > limit as u64 {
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
    let mut meta =
        vec![0; usize::try_from(meta_len).map_err(|_| invalid("metadata length too large"))?];
    file.read_exact(&mut meta).map_err(ioerr)?;
    let (mut metadata, deduplicated) = parse_metadata(&meta, &magic)?;
    if meta
        .len()
        .checked_add(metadata.smiles_bytes)
        .is_none_or(|n| n > limit)
    {
        return Err(invalid("index metadata exceeds max_metadata_bytes"));
    }
    let snapshot_len = read_u64(&mut file).map_err(ioerr)?;
    let max_snapshot = (max_entries as u64)
        .checked_mul(257)
        .and_then(|n| n.checked_add(309))
        .ok_or_else(|| invalid("max_entries is too large"))?;
    if snapshot_len > max_snapshot {
        return Err(invalid("index snapshot exceeds max_entries"));
    }
    let core_end = snapshot_len_pos
        .checked_add(8)
        .and_then(|n| n.checked_add(snapshot_len))
        .ok_or_else(|| invalid("snapshot size overflow"))?;
    let smiles_offset = core_end
        .checked_add(32)
        .ok_or_else(|| invalid("snapshot size overflow"))?;
    if smiles_offset.checked_add(metadata.smiles_bytes as u64) != Some(file_len) {
        return Err(invalid("index snapshot length mismatch"));
    }
    // Hash the exact bytes used to construct the index. This binds the
    // already-parsed metadata to the fingerprint stream in a single pass.
    let mut hash = Sha256::new();
    hash.update(magic);
    hash.update(meta_len.to_le_bytes());
    hash.update(&meta);
    drop(meta);
    hash.update(snapshot_len.to_le_bytes());
    let index = {
        // Bound the buffered reader to the embedded core so prefetch cannot
        // consume the following outer checksum or SMILES section. Hash below
        // the buffer to update the outer digest once per block, not per bit.
        let stream = std::io::BufReader::with_capacity(
            64 * 1024,
            HashingReader {
                inner: (&mut file).take(snapshot_len),
                hash: &mut hash,
            },
        );
        chematic_fp::PreparedFingerprintIndex::read_snapshot(stream, max_entries).map_err(ioerr)?
    };
    let mut expected = [0u8; 32];
    file.read_exact(&mut expected).map_err(ioerr)?;
    if hash.finalize().as_slice() != expected {
        return Err(invalid("index snapshot checksum mismatch"));
    }
    let count = index.len();
    let original_indices = row_ids(
        std::mem::take(&mut metadata.original_indices),
        &metadata.failed_indices,
        &magic,
        count,
    )?;
    let inner = if metadata.population_sorted {
        PreparedIndexStorage::PopulationSorted(index.into_population_sorted())
    } else {
        PreparedIndexStorage::Original(index)
    };
    Ok(PyPreparedFingerprintIndex {
        inner,
        original_indices,
        failed_indices: metadata.failed_indices,
        smiles: SmilesStorage::Lazy {
            file: Mutex::new(file),
            offset: smiles_offset,
            size: metadata.smiles_bytes,
            count,
            deduplicated,
            expanded_limit: limit,
            digest: metadata.smiles_digest,
            cached: OnceLock::new(),
            expanded: OnceLock::new(),
        },
    })
}
