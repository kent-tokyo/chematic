//! Bounded native scans of copied chunks from the Python mapped snapshot.
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyBytes;
use serde::Deserialize;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Clone, Copy, Debug)]
struct Hit {
    score: f64,
    id: usize,
}
impl PartialEq for Hit {
    fn eq(&self, other: &Self) -> bool {
        self.score == other.score && self.id == other.id
    }
}
impl Eq for Hit {}
impl PartialOrd for Hit {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Hit {
    // The worst hit is on top: lower score, then larger input ID.
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .score
            .total_cmp(&self.score)
            .then(self.id.cmp(&other.id))
    }
}

/// Search a bounded contiguous chunk of already-verified core records.
/// The bytes are immutable copies owned by Python, so scanning can release
/// the GIL without relying on the lifetime of a mutable external file.
#[pyfunction]
#[pyo3(name = "_scan_mapped_chunk")]
fn scan_chunk(
    py: Python<'_>,
    query: &[u8],
    records: &[u8],
    count: usize,
    portable: bool,
    threshold: f64,
    limit: usize,
) -> PyResult<Vec<(usize, f64)>> {
    if query.len() != 256 || !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
        return Err(PyValueError::new_err("invalid fingerprint or threshold"));
    }
    py.detach(|| scan(query, records, count, portable, threshold, limit))
        .map_err(PyValueError::new_err)
}

fn scan(
    query: &[u8],
    records: &[u8],
    count: usize,
    portable: bool,
    threshold: f64,
    limit: usize,
) -> Result<Vec<(usize, f64)>, &'static str> {
    let query_count = crate::fingerprint_similarity::popcount(query);
    let mut heap: BinaryHeap<Hit> = BinaryHeap::new();
    let mut pos = 0usize;
    for id in 0..count {
        let (intersection, fp_count) = if portable {
            let tag = *records.get(pos).ok_or("truncated fingerprint")?;
            pos += 1;
            match tag {
                0 => dense(query, records, &mut pos)?,
                1 => {
                    let n = usize::from(*records.get(pos).ok_or("truncated fingerprint")?);
                    pos += 1;
                    if n > 127 {
                        return Err("invalid sparse fingerprint length");
                    }
                    let end = pos.checked_add(n * 2).ok_or("invalid fingerprint length")?;
                    let bits = records.get(pos..end).ok_or("truncated fingerprint")?;
                    let mut previous = None;
                    let mut intersection = 0u64;
                    for chunk in bits.as_chunks::<2>().0 {
                        let bit = usize::from(u16::from_le_bytes([chunk[0], chunk[1]]));
                        if bit >= 2048 || previous.is_some_and(|p| bit <= p) {
                            return Err("invalid sparse fingerprint position");
                        }
                        previous = Some(bit);
                        intersection += u64::from((query[bit / 8] >> (bit % 8)) & 1);
                    }
                    pos = end;
                    (intersection, n as u64)
                }
                2 => {
                    let n = usize::from(*records.get(pos).ok_or("truncated fingerprint")?);
                    pos += 1;
                    let mut intersection = 0u64;
                    gap_positions(records, &mut pos, n, |bit| {
                        intersection += u64::from((query[bit / 8] >> (bit % 8)) & 1);
                    })?;
                    (intersection, n as u64)
                }
                _ => return Err("unknown fingerprint encoding"),
            }
        } else {
            dense(query, records, &mut pos)?
        };
        let union = query_count + fp_count - intersection;
        let score = if union == 0 {
            1.0
        } else {
            intersection as f64 / union as f64
        };
        if score >= threshold && limit != 0 {
            let hit = Hit { score, id };
            if heap.len() < limit {
                heap.push(hit);
            } else if heap.peek().is_some_and(|worst| hit < *worst) {
                heap.pop();
                heap.push(hit);
            }
        }
    }
    if pos != records.len() {
        return Err("trailing fingerprint bytes");
    }
    Ok(heap.into_iter().map(|hit| (hit.id, hit.score)).collect())
}

fn dense(query: &[u8], records: &[u8], pos: &mut usize) -> Result<(u64, u64), &'static str> {
    let end = pos.checked_add(256).ok_or("invalid fingerprint length")?;
    let bytes = records.get(*pos..end).ok_or("truncated fingerprint")?;
    *pos = end;
    let mut both = 0u64;
    let mut population = 0u64;
    for (a, b) in query
        .as_chunks::<8>()
        .0
        .iter()
        .zip(bytes.as_chunks::<8>().0)
    {
        let q = u64::from_le_bytes(*a);
        let fp = u64::from_le_bytes(*b);
        both += u64::from((q & fp).count_ones());
        population += u64::from(fp.count_ones());
    }
    Ok((both, population))
}

/// Visit the `count` bit positions of a CHFPIDX3 gap row (255 continues).
fn gap_positions(
    records: &[u8],
    pos: &mut usize,
    count: usize,
    mut visit: impl FnMut(usize),
) -> Result<(), &'static str> {
    let mut next = 0usize;
    for _ in 0..count {
        loop {
            let gap = *records.get(*pos).ok_or("truncated sparse fingerprint")?;
            *pos += 1;
            next += usize::from(gap);
            if next >= 2048 {
                return Err("invalid gap fingerprint position");
            }
            if gap != u8::MAX {
                break;
            }
        }
        visit(next);
        next += 1;
    }
    Ok(())
}

/// Validate at most 4096 variable-length records and return native-endian
/// absolute offsets as packed u64 bytes, plus the consumed byte count.
#[pyfunction]
#[pyo3(name = "_index_mapped_chunk")]
fn index_chunk(
    py: Python<'_>,
    records: &[u8],
    count: usize,
    absolute_start: u64,
) -> PyResult<(Py<PyBytes>, usize)> {
    if count > 4096 {
        return Err(PyValueError::new_err("too many records in one chunk"));
    }
    let (offsets, consumed) = py
        .detach(|| index_records(records, count, absolute_start))
        .map_err(PyValueError::new_err)?;
    Ok((PyBytes::new(py, &offsets).unbind(), consumed))
}

fn index_records(
    records: &[u8],
    count: usize,
    absolute_start: u64,
) -> Result<(Vec<u8>, usize), &'static str> {
    let mut offsets = Vec::with_capacity(count * 8);
    let mut pos = 0usize;
    for _ in 0..count {
        let absolute = absolute_start
            .checked_add(u64::try_from(pos).map_err(|_| "offset overflow")?)
            .ok_or("offset overflow")?;
        offsets.extend_from_slice(&absolute.to_ne_bytes());
        let tag = *records.get(pos).ok_or("truncated fingerprint record")?;
        pos += 1;
        match tag {
            0 => {
                pos = pos.checked_add(256).ok_or("fingerprint length overflow")?;
                if pos > records.len() {
                    return Err("truncated fingerprint record");
                }
            }
            1 => {
                let bits = usize::from(*records.get(pos).ok_or("truncated sparse fingerprint")?);
                pos += 1;
                if bits > 127 {
                    return Err("invalid sparse fingerprint length");
                }
                let end = pos
                    .checked_add(bits * 2)
                    .ok_or("fingerprint length overflow")?;
                let encoded = records
                    .get(pos..end)
                    .ok_or("truncated sparse fingerprint")?;
                let mut previous = None;
                for chunk in encoded.as_chunks::<2>().0 {
                    let bit = u16::from_le_bytes([chunk[0], chunk[1]]);
                    if bit >= 2048 || previous.is_some_and(|p| bit <= p) {
                        return Err("invalid sparse fingerprint position");
                    }
                    previous = Some(bit);
                }
                pos = end;
            }
            2 => {
                let bits = usize::from(*records.get(pos).ok_or("truncated sparse fingerprint")?);
                pos += 1;
                gap_positions(records, &mut pos, bits, |_| {})?;
            }
            _ => return Err("unknown fingerprint encoding"),
        }
    }
    Ok((offsets, pos))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SplitMetadata {
    original_indices: Vec<u64>,
    failed_indices: Vec<u64>,
    population_sorted: bool,
    smiles_bytes: u64,
    smiles_digest: [u8; 32],
    #[serde(default)]
    #[allow(dead_code)] // Expansion happens only in the native loader.
    deduplicated_smiles: Option<bool>,
}

/// Validate split-envelope metadata without expanding each row ID into a
/// separate Python integer. Returned IDs use native-endian packed u64 values.
#[pyfunction]
#[pyo3(name = "_parse_mapped_metadata")]
fn parse_metadata(
    py: Python<'_>,
    raw: &[u8],
    max_entries: usize,
) -> PyResult<(Py<PyBytes>, u64, Py<PyBytes>)> {
    let (ids, smiles_bytes, digest) = py
        .detach(|| parse_split_metadata(raw, max_entries))
        .map_err(PyValueError::new_err)?;
    Ok((
        PyBytes::new(py, &ids).unbind(),
        smiles_bytes,
        PyBytes::new(py, &digest).unbind(),
    ))
}

fn parse_split_metadata(
    raw: &[u8],
    max_entries: usize,
) -> Result<(Vec<u8>, u64, [u8; 32]), String> {
    let meta: SplitMetadata = serde_json::from_slice(raw)
        .map_err(|error| format!("invalid snapshot metadata: {error}"))?;
    if meta.original_indices.len() > max_entries {
        return Err("snapshot entry count exceeds limit".into());
    }
    let total = meta
        .original_indices
        .len()
        .checked_add(meta.failed_indices.len())
        .ok_or("mapping length overflow")?;
    let mut good = meta.original_indices.iter().peekable();
    let mut bad = meta.failed_indices.iter().peekable();
    for value in 0..total {
        let expected = u64::try_from(value).map_err(|_| "mapping index overflow")?;
        if good.peek().is_some_and(|&&id| id == expected) {
            good.next();
        } else if bad.peek().is_some_and(|&&id| id == expected) {
            bad.next();
        } else {
            return Err("invalid original-index mapping".into());
        }
    }
    let bytes = meta
        .original_indices
        .len()
        .checked_mul(8)
        .ok_or("mapping length overflow")?;
    let mut packed = Vec::new();
    packed
        .try_reserve_exact(bytes)
        .map_err(|_| "cannot allocate index mapping")?;
    for id in meta.original_indices {
        packed.extend_from_slice(&id.to_ne_bytes());
    }
    let _ = meta.population_sorted; // Search scans insertion order in both layouts.
    Ok((packed, meta.smiles_bytes, meta.smiles_digest))
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(scan_chunk, m)?)?;
    m.add_function(wrap_pyfunction!(index_chunk, m)?)?;
    m.add_function(wrap_pyfunction!(parse_metadata, m)?)
}
