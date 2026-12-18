//! Checksummed changes between two stable-ID in-memory indexes.
use super::{BitVec2048, DynamicFingerprintIndex, build_popcount_buckets};
use sha2::{Digest, Sha256};
use std::io::{self, Cursor, Read, Write};

const MAGIC: &[u8; 8] = b"CHDDEL01";
const FIXED: u64 = 8 + 32 + 8 + 8 + 8 + 8 + 32;
const ADDED: u64 = 8 + 1 + 256;
fn bad(s: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s)
}
fn u64read(r: &mut impl Read) -> io::Result<u64> {
    let mut bytes = [0u8; 8];
    r.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}
fn to_usize(n: u64) -> io::Result<usize> {
    usize::try_from(n).map_err(|_| bad("delta integer exceeds platform"))
}
struct HashSink(Sha256);
impl Write for HashSink {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.update(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
fn fingerprint(index: &DynamicFingerprintIndex) -> io::Result<[u8; 32]> {
    let mut sink = HashSink(Sha256::new());
    index.write_snapshot(&mut sink)?;
    Ok(sink.0.finalize().into())
}

impl DynamicFingerprintIndex {
    /// Write changes from `self` to `target`, binding the delta to this exact
    /// base snapshot. Existing live fingerprints cannot be changed or revived.
    /// Full snapshot hashing and comparison is O(base size); the delta itself
    /// contains only new fingerprints, deleted IDs and pruned tombstones.
    /// Caller publishes it atomically when writing a file.
    pub fn write_delta<W: Write>(&self, target: &Self, mut out: W) -> io::Result<()> {
        if self.profile() != target.profile() || target.next_id < self.next_id {
            return Err(bad("incompatible delta target"));
        }
        let mut deleted = Vec::new();
        let mut pruned = Vec::new();
        let mut target_pos = 0;
        for (i, &id) in self.ids.iter().enumerate() {
            if target.ids.get(target_pos).is_some_and(|&other| other < id) {
                return Err(bad("delta reintroduces a compacted ID"));
            }
            let matched = target.ids.get(target_pos) == Some(&id);
            if matched {
                let j = target_pos;
                if self.index.fingerprints[i] != target.index.fingerprints[j]
                    || (!self.live[i] && target.live[j])
                {
                    return Err(bad("delta modifies or revives an existing fingerprint"));
                }
                target_pos += 1;
            }
            if self.live[i] && (!matched || !target.live[target_pos - 1]) {
                deleted.push(id);
            }
            if !matched {
                pruned.push(id);
            }
        }
        if target
            .ids
            .get(target_pos)
            .is_some_and(|&id| id < self.next_id)
        {
            return Err(bad("delta reintroduces a compacted ID"));
        }
        let first = target_pos;
        let added = &target.ids[first..];
        let mut hash = Sha256::new();
        macro_rules! emit {
            ($bytes:expr) => {{
                let bytes = $bytes;
                out.write_all(bytes)?;
                hash.update(bytes);
            }};
        }
        emit!(MAGIC);
        emit!(&fingerprint(self)?);
        emit!(&(target.next_id as u64).to_le_bytes());
        emit!(&(deleted.len() as u64).to_le_bytes());
        emit!(&(pruned.len() as u64).to_le_bytes());
        emit!(&(added.len() as u64).to_le_bytes());
        for id in deleted {
            emit!(&(id as u64).to_le_bytes());
        }
        for id in pruned {
            emit!(&(id as u64).to_le_bytes());
        }
        for (offset, id) in added.iter().enumerate() {
            let i = first + offset;
            emit!(&(*id as u64).to_le_bytes());
            emit!(&[u8::from(target.live[i])]);
            emit!(&target.index.fingerprints[i].to_le_bytes());
        }
        out.write_all(&hash.finalize())
    }

    /// Write a delta to a temporary file and atomically replace `path` only
    /// after writing and syncing succeed. The parent directory is not synced;
    /// callers requiring power-loss durability must sync it separately.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn save_delta_atomic(&self, target: &Self, path: &std::path::Path) -> io::Result<()> {
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(std::path::Path::new("."));
        let mut tmp = tempfile::NamedTempFile::new_in(parent)?;
        {
            let mut writer = io::BufWriter::new(tmp.as_file_mut());
            self.write_delta(target, &mut writer)?;
            writer.flush()?;
        }
        tmp.as_file().sync_all()?;
        tmp.persist(path).map_err(|error| error.error)?;
        Ok(())
    }

    /// Validate and apply a delta without changing `self` on error. Limits
    /// cover operations and allocated slots before any index mutation.
    pub fn apply_delta<R: Read>(
        &mut self,
        input: R,
        max_changes: usize,
        max_slots: usize,
    ) -> io::Result<()> {
        let max_bytes = (max_changes as u64)
            .checked_mul(ADDED)
            .and_then(|n| n.checked_add(FIXED))
            .ok_or_else(|| bad("delta limit overflow"))?;
        let mut data = Vec::new();
        let read_limit = max_bytes
            .checked_add(1)
            .ok_or_else(|| bad("delta limit overflow"))?;
        input.take(read_limit).read_to_end(&mut data)?;
        if data.len() as u64 > max_bytes || (data.len() as u64) < FIXED {
            return Err(bad("delta size exceeds limits or is truncated"));
        }
        let body_len = data.len() - 32;
        if Sha256::digest(&data[..body_len]).as_slice() != &data[body_len..] {
            return Err(bad("delta checksum mismatch"));
        }
        let mut r = Cursor::new(&data[..body_len]);
        let mut magic = [0u8; 8];
        r.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(bad("invalid delta magic"));
        }
        let mut base = [0u8; 32];
        r.read_exact(&mut base)?;
        if base != fingerprint(self)? {
            return Err(bad("delta does not match base index"));
        }
        let next = to_usize(u64read(&mut r)?)?;
        let deleted = to_usize(u64read(&mut r)?)?;
        let pruned = to_usize(u64read(&mut r)?)?;
        let added = to_usize(u64read(&mut r)?)?;
        if next < self.next_id
            || deleted
                .checked_add(pruned)
                .and_then(|n| n.checked_add(added))
                .is_none_or(|n| n > max_changes)
            || self
                .ids
                .len()
                .checked_sub(pruned)
                .and_then(|n| n.checked_add(added))
                .is_none_or(|n| n > max_slots)
        {
            return Err(bad("delta exceeds change or slot limit"));
        }
        let expected = FIXED
            .checked_sub(32)
            .and_then(|n| n.checked_add((deleted as u64).checked_mul(8)?))
            .and_then(|n| n.checked_add((pruned as u64).checked_mul(8)?))
            .and_then(|n| n.checked_add((added as u64).checked_mul(ADDED)?))
            .ok_or_else(|| bad("delta size overflow"))?;
        if expected != body_len as u64 {
            return Err(bad("delta length mismatch"));
        }
        if pruned == 0 {
            return self.apply_unpruned_delta(&mut r, next, deleted, added);
        }
        let mut next_index = self.clone();
        let mut last = None;
        for _ in 0..deleted {
            let id = to_usize(u64read(&mut r)?)?;
            if last.is_some_and(|prev| id <= prev) || !next_index.remove(id) {
                return Err(bad("invalid deleted ID"));
            }
            last = Some(id);
        }
        let mut prune_ids = Vec::new();
        prune_ids
            .try_reserve_exact(pruned)
            .map_err(|_| bad("cannot allocate pruned IDs"))?;
        last = None;
        for _ in 0..pruned {
            let id = to_usize(u64read(&mut r)?)?;
            let pos = next_index
                .ids
                .binary_search(&id)
                .map_err(|_| bad("invalid pruned ID"))?;
            if last.is_some_and(|prev| id <= prev) || next_index.live[pos] {
                return Err(bad("invalid pruned ID"));
            }
            prune_ids.push(id);
            last = Some(id);
        }
        if !prune_ids.is_empty() {
            let mut pruned = prune_ids.iter().peekable();
            let keep: Vec<bool> = next_index
                .ids
                .iter()
                .map(|id| {
                    if pruned.peek().is_some_and(|&&removed| removed == *id) {
                        pruned.next();
                        false
                    } else {
                        true
                    }
                })
                .collect();
            let mut i = 0;
            next_index.index.fingerprints.retain(|_| {
                let result = keep[i];
                i += 1;
                result
            });
            let mut i = 0;
            next_index.index.popcounts.retain(|_| {
                let result = keep[i];
                i += 1;
                result
            });
            let mut i = 0;
            next_index.live.retain(|_| {
                let result = keep[i];
                i += 1;
                result
            });
            let mut i = 0;
            next_index.ids.retain(|_| {
                let result = keep[i];
                i += 1;
                result
            });
        }
        next_index
            .ids
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta IDs"))?;
        next_index
            .live
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta flags"))?;
        next_index
            .index
            .fingerprints
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta fingerprints"))?;
        next_index
            .index
            .popcounts
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta counts"))?;
        last = None;
        for _ in 0..added {
            let id = to_usize(u64read(&mut r)?)?;
            let mut flag = [0u8; 1];
            r.read_exact(&mut flag)?;
            if id < self.next_id || id >= next || last.is_some_and(|prev| id <= prev) || flag[0] > 1
            {
                return Err(bad("invalid added ID or flag"));
            }
            let mut bytes = [0u8; 256];
            r.read_exact(&mut bytes)?;
            let mut words = [0u64; 32];
            for (word, chunk) in words.iter_mut().zip(bytes.chunks_exact(8)) {
                *word = u64::from_le_bytes(chunk.try_into().expect("eight bytes"));
            }
            let fp = BitVec2048::from_words(words);
            next_index.index.popcounts.push(fp.popcount());
            next_index.index.fingerprints.push(fp);
            next_index.ids.push(id);
            next_index.live.push(flag[0] == 1);
            next_index.active += usize::from(flag[0]);
            last = Some(id);
        }
        next_index.next_id = next;
        next_index.index.popcount_buckets = build_popcount_buckets(&next_index.index.popcounts);
        *self = next_index;
        Ok(())
    }

    /// Validate ordinary append/tombstone changes before touching logical
    /// state. Reserving capacity may change allocations on failure, but no
    /// IDs, fingerprints, flags or search results change until validation and
    /// all required reservations succeed.
    fn apply_unpruned_delta(
        &mut self,
        r: &mut Cursor<&[u8]>,
        next: usize,
        deleted: usize,
        added: usize,
    ) -> io::Result<()> {
        let mut removed = Vec::new();
        removed
            .try_reserve_exact(deleted)
            .map_err(|_| bad("cannot allocate deleted IDs"))?;
        let mut last = None;
        for _ in 0..deleted {
            let id = to_usize(u64read(r)?)?;
            let pos = self
                .ids
                .binary_search(&id)
                .map_err(|_| bad("invalid deleted ID"))?;
            if last.is_some_and(|prev| id <= prev) || !self.live[pos] {
                return Err(bad("invalid deleted ID"));
            }
            removed.push(pos);
            last = Some(id);
        }
        let mut additions = Vec::new();
        additions
            .try_reserve_exact(added)
            .map_err(|_| bad("cannot allocate delta additions"))?;
        last = None;
        for _ in 0..added {
            let id = to_usize(u64read(r)?)?;
            let mut flag = [0u8; 1];
            r.read_exact(&mut flag)?;
            if id < self.next_id || id >= next || last.is_some_and(|prev| id <= prev) || flag[0] > 1
            {
                return Err(bad("invalid added ID or flag"));
            }
            let mut bytes = [0u8; 256];
            r.read_exact(&mut bytes)?;
            let mut words = [0u64; 32];
            for (word, chunk) in words.iter_mut().zip(bytes.chunks_exact(8)) {
                *word = u64::from_le_bytes(chunk.try_into().expect("eight bytes"));
            }
            let fp = BitVec2048::from_words(words);
            let count = fp.popcount();
            additions.push((id, flag[0] == 1, fp, count));
            last = Some(id);
        }
        self.ids
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta IDs"))?;
        self.live
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta flags"))?;
        self.index
            .fingerprints
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta fingerprints"))?;
        self.index
            .popcounts
            .try_reserve(added)
            .map_err(|_| bad("cannot allocate delta counts"))?;

        // Pre-reserve every affected bucket before changing logical state.
        // When crossing the bucket threshold, construct the replacement from
        // existing and added populations before committing the update.
        let mut new_buckets = None;
        if added > 0 {
            let mut counts = [0usize; 2049];
            for (_, _, _, count) in &additions {
                counts[*count as usize] += 1;
            }
            if let Some(buckets) = &mut self.index.popcount_buckets {
                for (bucket, &n) in buckets.iter_mut().zip(&counts) {
                    bucket
                        .try_reserve(n)
                        .map_err(|_| bad("cannot allocate population buckets"))?;
                }
            } else if self.ids.len() + added >= super::super::POPCOUNT_BUCKET_MIN_ENTRIES {
                for &count in &self.index.popcounts {
                    counts[count as usize] += 1;
                }
                let mut buckets = Vec::new();
                buckets
                    .try_reserve_exact(2049)
                    .map_err(|_| bad("cannot allocate population buckets"))?;
                for n in counts {
                    let mut bucket = Vec::new();
                    bucket
                        .try_reserve_exact(n)
                        .map_err(|_| bad("cannot allocate population buckets"))?;
                    buckets.push(bucket);
                }
                for (i, &count) in self.index.popcounts.iter().enumerate() {
                    buckets[count as usize].push(i);
                }
                new_buckets = Some(buckets);
            }
        }
        if let Some(buckets) = new_buckets {
            self.index.popcount_buckets = Some(buckets);
        }
        for pos in removed {
            self.live[pos] = false;
            self.active -= 1;
        }
        for (id, live, fp, count) in additions {
            let pos = self.ids.len();
            self.ids.push(id);
            self.live.push(live);
            self.index.fingerprints.push(fp);
            self.index.popcounts.push(count);
            if let Some(buckets) = &mut self.index.popcount_buckets {
                buckets[count as usize].push(pos);
            }
            self.active += usize::from(live);
        }
        self.next_id = next;
        Ok(())
    }
}
