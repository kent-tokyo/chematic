//! Checksummed snapshots for stable IDs and tombstones.
use super::DynamicFingerprintIndex;
use crate::search::PreparedFingerprintIndex;
use sha2::{Digest, Sha256};
use std::io::{self, Read, Write};

const MAGIC: &[u8; 8] = b"CHDYN001";
struct HashWriter<W> {
    inner: W,
    hash: Sha256,
}
impl<W: Write> Write for HashWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(data)?;
        self.hash.update(&data[..n]);
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}
struct HashReader<R> {
    inner: R,
    hash: Sha256,
}
impl<R: Read> Read for HashReader<R> {
    fn read(&mut self, data: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(data)?;
        self.hash.update(&data[..n]);
        Ok(n)
    }
}
fn bad(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}
fn u64_to_usize(n: u64) -> io::Result<usize> {
    usize::try_from(n).map_err(|_| bad("integer exceeds platform capacity"))
}
fn read_u64(input: &mut impl Read) -> io::Result<u64> {
    let mut b = [0; 8];
    input.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}
fn read_id_mapping(
    input: &mut impl Read,
    count: usize,
    next_id: usize,
) -> io::Result<(Vec<usize>, Vec<bool>, usize)> {
    let mut ids = Vec::new();
    let mut live = Vec::new();
    let mut active = 0usize;
    for i in 0..count {
        let id = u64_to_usize(read_u64(input)?)?;
        let mut flag = [0];
        input.read_exact(&mut flag)?;
        if id >= next_id || (i > 0 && id <= ids[i - 1]) || flag[0] > 1 {
            return Err(bad("invalid dynamic snapshot mapping"));
        }
        ids.try_reserve(1)
            .map_err(|_| io::Error::other("cannot allocate IDs"))?;
        live.try_reserve(1)
            .map_err(|_| io::Error::other("cannot allocate tombstones"))?;
        ids.push(id);
        live.push(flag[0] == 1);
        active += usize::from(flag[0]);
    }
    Ok((ids, live, active))
}

fn portable_size(index: &PreparedFingerprintIndex) -> io::Result<u64> {
    let mut size = 8u64 + 1 + env!("CARGO_PKG_VERSION").len() as u64 + 1 + 4 + 8 + 32;
    for fp in &index.fingerprints {
        let bits = u64::from(fp.popcount());
        let entry = if bits <= 127 { 2 + bits * 2 } else { 257 };
        size = size
            .checked_add(entry)
            .ok_or_else(|| bad("snapshot size overflow"))?;
    }
    Ok(size)
}
impl DynamicFingerprintIndex {
    /// Serialize a bounded, checksummed snapshot, including deleted IDs.
    /// The checksum detects corruption but does not authenticate the source.
    /// The caller is responsible for atomic publication of output files.
    pub fn write_snapshot<W: Write>(&self, out: W) -> io::Result<()> {
        let mut out = HashWriter {
            inner: out,
            hash: Sha256::new(),
        };
        out.write_all(MAGIC)?;
        out.write_all(&(self.next_id as u64).to_le_bytes())?;
        out.write_all(&(self.ids.len() as u64).to_le_bytes())?;
        for (&id, &live) in self.ids.iter().zip(&self.live) {
            out.write_all(&(id as u64).to_le_bytes())?;
            out.write_all(&[u8::from(live)])?;
        }
        out.write_all(&portable_size(&self.index)?.to_le_bytes())?;
        self.index.write_portable_snapshot(&mut out)?;
        let mut full_hash = out.hash.clone();
        let checksum = out.hash.finalize();
        out.inner.write_all(&checksum)?;
        full_hash.update(checksum);
        let _ = self.snapshot_digest.set(full_hash.finalize().into());
        Ok(())
    }
    /// Restore a snapshot after verifying both checksums and all ID invariants.
    /// Limits apply before allocation. Results are withheld on any error.
    pub fn read_snapshot<R: Read>(input: R, max_slots: usize) -> io::Result<Self> {
        let mut input = HashReader {
            inner: input,
            hash: Sha256::new(),
        };
        let mut magic = [0; 8];
        input.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(bad("invalid dynamic snapshot magic"));
        }
        let next_id = u64_to_usize(read_u64(&mut input)?)?;
        let count = u64_to_usize(read_u64(&mut input)?)?;
        if count > max_slots {
            return Err(bad("dynamic snapshot exceeds slot limit"));
        }
        let (ids, live, active) = read_id_mapping(&mut input, count, next_id)?;
        let length = read_u64(&mut input)?;
        let limit = (count as u64)
            .checked_mul(257)
            .and_then(|n| n.checked_add(309))
            .ok_or_else(|| bad("snapshot size overflow"))?;
        if length > limit {
            return Err(bad("fingerprint snapshot exceeds size limit"));
        }
        let mut slice = (&mut input).take(length);
        let (index, canonical) =
            PreparedFingerprintIndex::read_snapshot_with_canonical(&mut slice, count)?;
        if slice.limit() != 0 || index.len() != count {
            return Err(bad("fingerprint count or length mismatch"));
        }
        let mut full_hash = input.hash.clone();
        let digest: [u8; 32] = input.hash.finalize().into();
        let mut actual = [0u8; 32];
        input.inner.read_exact(&mut actual)?;
        if digest != actual {
            return Err(bad("dynamic snapshot checksum mismatch"));
        }
        let mut extra = [0; 1];
        loop {
            match input.inner.read(&mut extra) {
                Ok(0) => break,
                Ok(_) => return Err(bad("trailing dynamic snapshot data")),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        let snapshot_digest = std::sync::OnceLock::new();
        if canonical {
            full_hash.update(actual);
            let _ = snapshot_digest.set(full_hash.finalize().into());
        }
        Ok(Self {
            index,
            ids,
            live,
            next_id,
            active,
            snapshot_digest,
        })
    }
    /// Write and atomically replace a snapshot in its destination directory.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn save_snapshot_atomic(&self, path: &std::path::Path) -> io::Result<()> {
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(std::path::Path::new("."));
        let mut tmp = tempfile::NamedTempFile::new_in(parent)?;
        {
            let mut writer = io::BufWriter::new(tmp.as_file_mut());
            self.write_snapshot(&mut writer)?;
            writer.flush()?;
        }
        tmp.as_file().sync_all()?;
        tmp.persist(path).map_err(|e| e.error)?;
        Ok(())
    }
}
