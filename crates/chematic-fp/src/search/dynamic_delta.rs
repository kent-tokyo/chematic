//! Checksummed changes between two stable-ID in-memory indexes.
use super::{BitVec2048, DynamicFingerprintIndex};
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
fn retain_except<T>(values: &mut Vec<T>, positions: &[usize]) {
    let mut current = 0usize;
    let mut removed = positions.iter().peekable();
    values.retain(|_| {
        let remove = removed.peek().is_some_and(|&&i| i == current);
        if remove {
            removed.next();
        }
        current += 1;
        !remove
    });
}
fn fingerprint(index: &DynamicFingerprintIndex) -> io::Result<[u8; 32]> {
    if let Some(digest) = index.snapshot_digest.get() {
        return Ok(*digest);
    }
    index.write_snapshot(io::sink())?;
    Ok(*index
        .snapshot_digest
        .get()
        .expect("successful snapshot caches digest"))
}

type DeltaAddition = (usize, bool, BitVec2048, u32);

fn read_delta_body(input: impl Read, max_changes: usize) -> io::Result<Vec<u8>> {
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
    Ok(data)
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
        let data = read_delta_body(input, max_changes)?;
        let body_len = data.len() - 32;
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
        self.apply_validated_delta(&mut r, next, deleted, pruned, added)
    }

    /// Validate append, deletion and pruning changes before touching logical
    /// state. Reserving capacity may change allocations on failure, but no
    /// IDs, fingerprints, flags or search results change until validation and
    /// all required reservations succeed.
    fn apply_validated_delta(
        &mut self,
        r: &mut Cursor<&[u8]>,
        next: usize,
        deleted: usize,
        pruned: usize,
        added: usize,
    ) -> io::Result<()> {
        let removed = self.read_deleted_positions(r, deleted)?;
        let prune_positions = self.read_pruned_positions(r, pruned, &removed)?;
        let additions = self.read_delta_additions(r, next, added)?;
        let extra = added.saturating_sub(pruned);
        self.ids
            .try_reserve(extra)
            .map_err(|_| bad("cannot allocate delta IDs"))?;
        self.live
            .try_reserve(extra)
            .map_err(|_| bad("cannot allocate delta flags"))?;
        self.index
            .fingerprints
            .try_reserve(extra)
            .map_err(|_| bad("cannot allocate delta fingerprints"))?;
        self.index
            .popcounts
            .try_reserve(extra)
            .map_err(|_| bad("cannot allocate delta counts"))?;

        let new_buckets = self.prepare_delta_buckets(&prune_positions, &additions)?;
        self.snapshot_digest.take();
        if pruned > 0 {
            self.index.popcount_buckets = new_buckets;
        } else if let Some(buckets) = new_buckets {
            self.index.popcount_buckets = Some(buckets);
        }
        for pos in removed {
            self.live[pos] = false;
            self.active -= 1;
        }
        if pruned > 0 {
            retain_except(&mut self.index.fingerprints, &prune_positions);
            retain_except(&mut self.index.popcounts, &prune_positions);
            retain_except(&mut self.live, &prune_positions);
            retain_except(&mut self.ids, &prune_positions);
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

    fn read_deleted_positions(
        &self,
        r: &mut Cursor<&[u8]>,
        deleted: usize,
    ) -> io::Result<Vec<usize>> {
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
        Ok(removed)
    }

    fn read_pruned_positions(
        &self,
        r: &mut Cursor<&[u8]>,
        pruned: usize,
        removed: &[usize],
    ) -> io::Result<Vec<usize>> {
        let mut prune_positions = Vec::new();
        prune_positions
            .try_reserve_exact(pruned)
            .map_err(|_| bad("cannot allocate pruned IDs"))?;
        let mut last = None;
        for _ in 0..pruned {
            let id = to_usize(u64read(r)?)?;
            let pos = self
                .ids
                .binary_search(&id)
                .map_err(|_| bad("invalid pruned ID"))?;
            if last.is_some_and(|prev| id <= prev)
                || (self.live[pos] && removed.binary_search(&pos).is_err())
            {
                return Err(bad("invalid pruned ID"));
            }
            prune_positions.push(pos);
            last = Some(id);
        }
        Ok(prune_positions)
    }

    fn read_delta_additions(
        &self,
        r: &mut Cursor<&[u8]>,
        next: usize,
        added: usize,
    ) -> io::Result<Vec<DeltaAddition>> {
        let mut additions = Vec::new();
        additions
            .try_reserve_exact(added)
            .map_err(|_| bad("cannot allocate delta additions"))?;
        let mut last = None;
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
            for (word, chunk) in words.iter_mut().zip(bytes.as_chunks::<8>().0) {
                *word = u64::from_le_bytes(*chunk);
            }
            let fp = BitVec2048::from_words(words);
            let count = fp.popcount();
            additions.push((id, flag[0] == 1, fp, count));
            last = Some(id);
        }
        Ok(additions)
    }

    fn prepare_delta_buckets(
        &mut self,
        prune_positions: &[usize],
        additions: &[DeltaAddition],
    ) -> io::Result<Option<Vec<Vec<usize>>>> {
        let pruned = prune_positions.len();
        let added = additions.len();
        // Pre-reserve every affected bucket before changing logical state.
        // When crossing the bucket threshold, construct the replacement from
        // existing and added populations before committing the update.
        let mut new_buckets = None;
        if pruned > 0 {
            let final_len = self.ids.len() - pruned + added;
            if final_len >= super::super::POPCOUNT_BUCKET_MIN_ENTRIES {
                let mut counts = [0usize; 2049];
                let mut skip = prune_positions.iter().peekable();
                for (pos, &count) in self.index.popcounts.iter().enumerate() {
                    if skip.peek().is_some_and(|&&n| n == pos) {
                        skip.next();
                    } else {
                        counts[count as usize] += 1;
                    }
                }
                for (_, _, _, count) in additions {
                    counts[*count as usize] += 1;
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
                let mut skip = prune_positions.iter().peekable();
                let mut new_pos = 0;
                for (pos, &count) in self.index.popcounts.iter().enumerate() {
                    if skip.peek().is_some_and(|&&n| n == pos) {
                        skip.next();
                    } else {
                        buckets[count as usize].push(new_pos);
                        new_pos += 1;
                    }
                }
                new_buckets = Some(buckets);
            }
        } else if added > 0 {
            let mut counts = [0usize; 2049];
            for (_, _, _, count) in additions {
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
        Ok(new_buckets)
    }
}

#[cfg(test)]
mod digest_cache_tests {
    use super::*;
    use crate::search::FpType;

    fn check(index: &DynamicFingerprintIndex) -> [u8; 32] {
        let digest = fingerprint(index).unwrap();
        let mut bytes = Vec::new();
        index.write_snapshot(&mut bytes).unwrap();
        assert_eq!(digest.as_slice(), Sha256::digest(bytes).as_slice());
        assert_eq!(index.snapshot_digest.get(), Some(&digest));
        digest
    }

    #[test]
    fn delta_rejects_reintroduced_ids_and_changed_existing_entries() {
        let ethanol = chematic_smiles::parse("CCO").unwrap();
        let benzene = chematic_smiles::parse("c1ccccc1").unwrap();
        let mut original = DynamicFingerprintIndex::new(FpType::Ecfp4);
        original.try_push(&ethanol).unwrap();
        original.try_push(&benzene).unwrap();

        for removed in [0, 1] {
            let mut compacted = original.clone();
            assert!(compacted.remove(removed));
            assert_eq!(compacted.compact(), 1);
            assert!(compacted.write_delta(&original, Vec::new()).is_err());
        }
        let mut deleted = original.clone();
        assert!(deleted.remove(0));
        assert!(deleted.write_delta(&original, Vec::new()).is_err());
        let mut changed = original.clone();
        changed.index.fingerprints[0] = changed.index.fingerprints[1].clone();
        assert!(original.write_delta(&changed, Vec::new()).is_err());
    }

    #[test]
    fn invalid_delta_headers_do_not_mutate_the_base() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let base = DynamicFingerprintIndex::new(FpType::Ecfp4);
        let mut target = base.clone();
        target.try_push(&mol).unwrap();
        let mut valid = Vec::new();
        base.write_delta(&target, &mut valid).unwrap();
        for offset in [0, 48] {
            let mut malformed = valid.clone();
            malformed[offset] ^= 1;
            let body_len = malformed.len() - 32;
            let checksum = Sha256::digest(&malformed[..body_len]);
            malformed[body_len..].copy_from_slice(&checksum);
            let mut restored = base.clone();
            assert!(restored.apply_delta(malformed.as_slice(), 3, 3).is_err());
            assert_eq!(check(&restored), check(&base));
        }
    }

    #[test]
    fn digest_tracks_mutations_clones_reload_and_delta_replay() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let mut base = DynamicFingerprintIndex::new(FpType::Ecfp4);
        base.try_push(&mol).unwrap();
        let base_digest = check(&base);
        let mut target = base.clone();
        assert_eq!(target.snapshot_digest.get(), Some(&base_digest));
        target.try_push(&mol).unwrap();
        assert!(target.snapshot_digest.get().is_none());
        let appended = check(&target);
        assert_ne!(base_digest, appended);
        assert!(target.remove(0));
        assert!(target.snapshot_digest.get().is_none());
        let deleted = check(&target);
        assert_ne!(appended, deleted);
        assert_eq!(target.compact(), 1);
        assert!(target.snapshot_digest.get().is_none());
        assert_ne!(deleted, check(&target));
        let mut delta = Vec::new();
        base.write_delta(&target, &mut delta).unwrap();
        let mut restored = base.clone();
        restored.apply_delta(delta.as_slice(), 3, 2).unwrap();
        assert!(restored.snapshot_digest.get().is_none());
        assert_eq!(check(&restored), check(&target));
        let mut saved = Vec::new();
        restored.write_snapshot(&mut saved).unwrap();
        let reloaded = DynamicFingerprintIndex::read_snapshot(saved.as_slice(), 2).unwrap();
        // A snapshot just written by this version is byte-for-byte canonical.
        assert!(reloaded.snapshot_digest.get().is_some());
        assert_eq!(check(&reloaded), check(&target));
    }

    #[test]
    fn failed_snapshot_write_does_not_cache_partial_digest() {
        struct FailAfter(usize);
        impl Write for FailAfter {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                if self.0 == 0 {
                    return Err(io::Error::other("intentional write failure"));
                }
                let n = self.0.min(bytes.len());
                self.0 -= n;
                Ok(n)
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let mut bytes = Vec::new();
        DynamicFingerprintIndex::new(FpType::Ecfp4)
            .write_snapshot(&mut bytes)
            .unwrap();
        for remaining in [0, bytes.len() - 1] {
            let index = DynamicFingerprintIndex::new(FpType::Ecfp4);
            assert!(index.write_snapshot(FailAfter(remaining)).is_err());
            assert!(index.snapshot_digest.get().is_none());
            check(&index);
        }
    }

    #[test]
    fn compatible_noncanonical_snapshot_is_not_used_as_canonical_identity() {
        let mol = chematic_smiles::parse("CCO").unwrap();
        let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
        index.try_push(&mol).unwrap();
        let mut data = Vec::new();
        index.write_snapshot(&mut data).unwrap();
        let size_pos = 24 + 9; // header plus one ID/flag pair
        let len = u64::from_le_bytes(data[size_pos..size_pos + 8].try_into().unwrap()) as usize;
        let start = size_pos + 8;
        let end = start + len;
        assert_eq!(&data[start..start + 8], b"CHFPIDX2");
        data[start + 9] = b'9'; // Different producer, same algorithm epoch.
        let inner = Sha256::digest(&data[start..end - 32]);
        data[end - 32..end].copy_from_slice(&inner);
        let outer = Sha256::digest(&data[..end]);
        data[end..end + 32].copy_from_slice(&outer);
        let raw_digest = Sha256::digest(&data);
        let restored = DynamicFingerprintIndex::read_snapshot(data.as_slice(), 1).unwrap();
        assert!(restored.snapshot_digest.get().is_none());
        assert_ne!(check(&restored).as_slice(), raw_digest.as_slice());
        assert_eq!(check(&restored), check(&index));
    }

    #[test]
    fn dense_sparse_boundary_controls_read_cache_safely() {
        let mut index = DynamicFingerprintIndex::new(FpType::Ecfp4);
        for count in [127, 128] {
            let mut fp = BitVec2048::new();
            for bit in 0..count {
                fp.set(bit);
            }
            index.index.push_fingerprint(fp);
            index.ids.push(index.next_id);
            index.live.push(true);
            index.next_id += 1;
            index.active += 1;
        }
        let mut canonical = Vec::new();
        index.write_snapshot(&mut canonical).unwrap();
        let restored = DynamicFingerprintIndex::read_snapshot(canonical.as_slice(), 2).unwrap();
        assert_eq!(
            restored.snapshot_digest.get().copied(),
            Some(Sha256::digest(&canonical).into())
        );
        assert_eq!(check(&restored), check(&index));

        // Rewrite the first, 127-bit sparse record in valid dense form.
        // The reader accepts it, but canonical output would choose sparse.
        let size_pos = 24 + 2 * 9;
        let length =
            u64::from_le_bytes(canonical[size_pos..size_pos + 8].try_into().unwrap()) as usize;
        let start = size_pos + 8;
        let end = start + length;
        let header = 8 + 1 + canonical[start + 8] as usize + 1 + 4 + 8;
        let rec = start + header;
        assert_eq!(&canonical[rec..rec + 2], &[1, 127]);
        let mut dense = [0u8; 256];
        for &chunk in canonical[rec + 2..rec + 256].as_chunks::<2>().0 {
            let bit = u16::from_le_bytes(chunk) as usize;
            dense[bit / 8] |= 1 << (bit % 8);
        }
        let mut core = canonical[start..rec].to_vec();
        core.push(0);
        core.extend_from_slice(&dense);
        core.extend_from_slice(&canonical[rec + 256..end - 32]);
        core.extend_from_slice(&Sha256::digest(&core));
        let mut altered = canonical[..size_pos].to_vec();
        altered.extend_from_slice(&(core.len() as u64).to_le_bytes());
        altered.extend_from_slice(&core);
        altered.extend_from_slice(&Sha256::digest(&altered));
        let restored = DynamicFingerprintIndex::read_snapshot(altered.as_slice(), 2).unwrap();
        assert!(restored.snapshot_digest.get().is_none());
        assert_eq!(check(&restored), check(&index));
        assert_ne!(
            check(&restored).as_slice(),
            Sha256::digest(&altered).as_slice()
        );
    }
}
