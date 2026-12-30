//! Verified, private snapshot copies for repeated bounded-memory searches.
//!
//! Opening copies the input to an unnamed temporary file, verifies its full
//! checksum, and builds an in-memory population-to-ID index. The caller's
//! file can then be replaced or changed without changing the private copy.
//! This is an ephemeral search handle, not an authenticated or mmap database.
use crate::io_errors::{alloc_error, input_error};
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::io::{self, Read, Seek, SeekFrom, Write};

use chematic_core::positional_file::PositionalFile;

use crate::bitvec::BitVec2048;
use crate::search::FpType;
use crate::snapshot_scan::{SnapshotScanOptions, scan_snapshot};

/// A private, verified snapshot and a compact index of bit populations.
///
/// Space is one temporary snapshot copy plus approximately four bytes per
/// indexed fingerprint; portable variable-width snapshots need another eight
/// bytes per fingerprint for offsets. Dropping closes the temporary file.
pub struct VerifiedSnapshot {
    file: PositionalFile,
    profile: FpType,
    count: usize,
    fingerprint_offset: u64,
    portable_offsets: Option<Vec<u64>>,
    buckets: Vec<Vec<u32>>,
    policy: VerifiedAccessPolicy,
}

/// How a search chooses to read fingerprints from the private copy.
///
/// Every policy returns identical hits, scores, tie order and match counts;
/// only the read pattern and therefore the speed differ.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum VerifiedAccessPolicy {
    /// Read candidates only while the population-bound candidate set (for a
    /// batch, the union over queries) is below [`DENSE_CANDIDATE_PERCENT`] of
    /// the snapshot; otherwise read every fingerprint sequentially.
    #[default]
    Auto,
    /// Always read every fingerprint in large sequential blocks.
    Sequential,
    /// Always read only candidate fingerprints in ascending ID order,
    /// coalescing nearby IDs into one read.
    Candidates,
}

/// The read pattern a search actually used.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VerifiedAccess {
    /// No fingerprint could meet any threshold; nothing was read.
    None,
    /// Every fingerprint was read in ascending ID order.
    Sequential,
    /// Only candidate fingerprints were read, in ascending ID order.
    Candidates,
}

/// Candidate share, in percent of indexed fingerprints, at or above which
/// [`VerifiedAccessPolicy::Auto`] switches to a sequential read.
pub const DENSE_CANDIDATE_PERCENT: usize = 90;

/// Fingerprints per sequential read and the widest span coalesced into one
/// candidate read (64 KiB).
const BLOCK_ENTRIES: usize = 256;

/// Largest ID gap bridged when coalescing candidate reads (2 KiB of unused
/// bytes), which costs less than a separate seek and read.
const MAX_GAP_ENTRIES: usize = 8;

/// Exact threshold matches against a verified private snapshot.
#[derive(Debug, Clone, PartialEq)]
pub struct VerifiedSearchReport {
    pub profile: FpType,
    /// Entries validated and indexed at open, not entries read by this query.
    pub entries_indexed: usize,
    pub matching_count: usize,
    /// Score descending, then original snapshot ID ascending.
    pub hits: Vec<(usize, f64)>,
}

/// Observable search work. A candidate requires one fingerprint read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VerifiedSearchStats {
    pub population_candidates: usize,
    /// Fingerprints scored or skipped after being read: equal to
    /// `population_candidates` for a candidate read, and to the snapshot size
    /// for a sequential read.
    pub fingerprints_read: usize,
    pub matching_count: usize,
    pub access: VerifiedAccess,
}

/// One query for a verified batch search.
#[derive(Debug, Clone, Copy)]
pub struct VerifiedQuery<'a> {
    pub fingerprint: &'a BitVec2048,
    pub threshold: f64,
    pub k: usize,
}

/// Limits checked before any batch search work begins.
#[derive(Debug, Clone, Copy)]
pub struct VerifiedBatchLimits {
    pub max_queries: usize,
    pub max_results_per_query: usize,
    pub max_total_results: usize,
}

/// Results and logical fingerprint reads for one batch.
#[derive(Debug, Clone, PartialEq)]
pub struct VerifiedBatchReport {
    pub reports: Vec<VerifiedSearchReport>,
    /// Population-bound candidates for each query, in query order.
    pub candidates_per_query: Vec<usize>,
    /// Fingerprints read once for at least one query (all of them for a
    /// sequential read). This is not a physical disk-read count; the
    /// operating system may cache pages.
    pub fingerprints_read: usize,
    /// Size of the union of all queries' candidate sets.
    pub union_candidates: usize,
    pub access: VerifiedAccess,
}

#[derive(Debug, PartialEq)]
struct Hit(usize, f64);
impl Eq for Hit {}
impl Ord for Hit {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .1
            .total_cmp(&self.1)
            .then_with(|| self.0.cmp(&other.0))
    }
}
impl PartialOrd for Hit {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl VerifiedSnapshot {
    /// Copy and validate a finite snapshot before exposing any search results.
    ///
    /// The checksum detects accidental corruption; it does not authenticate
    /// the source. Copying consumes temporary disk space and may fail if the
    /// filesystem lacks capacity. Profiles and crate versions must match.
    /// CHFPIDX2 and CHFPIDX3 stay compressed in the private temporary file.
    pub fn open<R: Read>(
        mut source: R,
        expected_profile: FpType,
        max_entries: usize,
    ) -> io::Result<Self> {
        if max_entries > u32::MAX as usize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "entry limit exceeds ID capacity",
            ));
        }
        let max_bytes = (max_entries as u64)
            .checked_mul(257)
            .and_then(|n| n.checked_add(309))
            .ok_or_else(input_error("snapshot limit overflows"))?;
        let mut file = tempfile::tempfile()?;
        let copied = io::copy(&mut source.by_ref().take(max_bytes + 1), &mut file)?;
        if copied > max_bytes {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "snapshot exceeds size limit",
            ));
        }
        file.flush()?;
        file.seek(SeekFrom::Start(0))?;
        let mut magic = [0u8; 8];
        file.read_exact(&mut magic)?;
        if &magic == b"CHFPIDX2" || &magic == b"CHFPIDX3" {
            file.seek(SeekFrom::Start(0))?;
            return Self::open_portable(file, expected_profile, max_entries);
        }
        if &magic != b"CHFPIDX1" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "verified random access requires CHFPIDX1",
            ));
        }
        file.seek(SeekFrom::Start(0))?;
        let verified = scan_snapshot(
            &mut file,
            expected_profile,
            &BitVec2048::new(),
            SnapshotScanOptions {
                threshold: 1.0,
                k: 0,
                max_entries,
                max_results: 0,
            },
        )?;
        file.seek(SeekFrom::Start(8))?;
        let mut version_len = [0u8; 1];
        file.read_exact(&mut version_len)?;
        let fingerprint_offset = 18u64 + u64::from(version_len[0]);
        file.seek(SeekFrom::Start(fingerprint_offset))?;
        let mut buckets = vec![Vec::new(); 2049];
        let mut bytes = [0u8; 256];
        for id in 0..verified.entries_scanned {
            file.read_exact(&mut bytes)?;
            let population = bytes.iter().map(|byte| byte.count_ones()).sum::<u32>() as usize;
            buckets[population]
                .try_reserve(1)
                .map_err(alloc_error("cannot allocate population index"))?;
            buckets[population].push(id as u32);
        }
        Ok(Self {
            file: PositionalFile::new(file),
            profile: expected_profile,
            count: verified.entries_scanned,
            fingerprint_offset,
            portable_offsets: None,
            buckets,
            policy: VerifiedAccessPolicy::Auto,
        })
    }

    // Verify portable records while indexing their byte offsets. Retain the
    // compressed private copy so opening never writes an expanded second file.
    fn open_portable(
        mut source: std::fs::File,
        expected_profile: FpType,
        max_entries: usize,
    ) -> io::Result<Self> {
        use crate::search::persistence::{
            read_compatible_snapshot_header, read_snapshot_fingerprint, verify_snapshot_end,
        };
        use sha2::Sha256;
        let mut hash = Sha256::default();
        let (profile, count, portable, _) =
            read_compatible_snapshot_header(&mut source, &mut hash, max_entries, None)?;
        if !portable || profile != expected_profile {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "fingerprint profile or format mismatch",
            ));
        }
        let mut buckets: Vec<Vec<u32>> = vec![Vec::new(); 2049];
        let mut offsets = Vec::new();
        offsets
            .try_reserve_exact(
                count
                    .checked_add(1)
                    .ok_or_else(input_error("offset count overflows"))?,
            )
            .map_err(alloc_error("cannot allocate fingerprint offsets"))?;
        let position = source.stream_position()?;
        let mut reader = CountingReader {
            inner: io::BufReader::new(&mut source),
            position,
        };
        for id in 0..count {
            offsets.push(reader.position);
            let fp = read_snapshot_fingerprint(&mut reader, &mut hash, true)?;
            let population = fp.popcount() as usize;
            buckets[population]
                .try_reserve(1)
                .map_err(alloc_error("cannot allocate population index"))?;
            buckets[population].push(id as u32);
        }
        offsets.push(reader.position);
        verify_snapshot_end(&mut reader, hash)?;
        Ok(Self {
            file: PositionalFile::new(source),
            profile,
            count,
            fingerprint_offset: 0,
            portable_offsets: Some(offsets),
            buckets,
            policy: VerifiedAccessPolicy::Auto,
        })
    }

    pub fn len(&self) -> usize {
        self.count
    }
    pub fn is_empty(&self) -> bool {
        self.count == 0
    }
    pub fn profile(&self) -> FpType {
        self.profile
    }
    /// Logical length of the private backing file, including snapshot headers
    /// and checksums. This is not an operating-system disk-allocation count.
    pub fn backing_file_len(&self) -> io::Result<u64> {
        Ok(self.file.file().metadata()?.len())
    }
    pub fn access_policy(&self) -> VerifiedAccessPolicy {
        self.policy
    }
    /// Choose how later searches read fingerprints. Results do not change.
    pub fn set_access_policy(&mut self, policy: VerifiedAccessPolicy) {
        self.policy = policy;
    }

    /// Search the private copy. Results use the snapshot's insertion-order IDs.
    /// The returned candidate count is a population bound and is not a count
    /// of unique disk pages or physical storage reads.
    pub fn search(
        &mut self,
        query: &BitVec2048,
        options: SnapshotScanOptions,
    ) -> io::Result<(VerifiedSearchReport, VerifiedSearchStats)> {
        if !options.threshold.is_finite()
            || !(0.0..=1.0).contains(&options.threshold)
            || options.k > options.max_results
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid search options",
            ));
        }
        if self.count > options.max_entries {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "entry limit exceeded",
            ));
        }
        let query = VerifiedQuery {
            fingerprint: query,
            threshold: options.threshold,
            k: options.k,
        };
        let mut batch = self.run(&[query])?;
        let report = batch.reports.remove(0);
        let stats = VerifiedSearchStats {
            population_candidates: batch.candidates_per_query[0],
            fingerprints_read: batch.fingerprints_read,
            matching_count: report.matching_count,
            access: batch.access,
        };
        Ok((report, stats))
    }

    /// Evaluate independent thresholds and top-k limits in one pass over the
    /// union of their population buckets. Errors never return partial results.
    pub fn search_batch(
        &mut self,
        queries: &[VerifiedQuery<'_>],
        limits: VerifiedBatchLimits,
    ) -> io::Result<VerifiedBatchReport> {
        if queries.is_empty() || queries.len() > limits.max_queries {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "query count outside limit",
            ));
        }
        let mut total = 0usize;
        for q in queries {
            if !q.threshold.is_finite()
                || !(0.0..=1.0).contains(&q.threshold)
                || q.k > limits.max_results_per_query
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid query options",
                ));
            }
            total = total
                .checked_add(q.k)
                .ok_or_else(input_error("total result count overflows"))?;
        }
        if total > limits.max_total_results {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "total result count exceeds limit",
            ));
        }
        self.run(queries)
    }

    /// Shared search core: plan the read from bucket sizes, read, score.
    fn run(&mut self, queries: &[VerifiedQuery<'_>]) -> io::Result<VerifiedBatchReport> {
        let mut states = Vec::new();
        states
            .try_reserve_exact(queries.len())
            .map_err(alloc_error("cannot allocate query state"))?;
        for q in queries {
            let mut heap = BinaryHeap::new();
            heap.try_reserve(q.k.min(self.count))
                .map_err(alloc_error("cannot allocate results"))?;
            states.push(QueryState {
                query: *q,
                count: q.fingerprint.popcount(),
                heap,
                matches: 0,
                candidates: 0,
            });
        }
        let plan = ReadPlan::new(&self.buckets, &mut states)?;
        let access = match (plan.union, self.policy) {
            (0, _) => VerifiedAccess::None,
            (_, VerifiedAccessPolicy::Sequential) => VerifiedAccess::Sequential,
            (_, VerifiedAccessPolicy::Candidates) => VerifiedAccess::Candidates,
            (union, VerifiedAccessPolicy::Auto) => {
                if union.saturating_mul(100) >= self.count.saturating_mul(DENSE_CANDIDATE_PERCENT) {
                    VerifiedAccess::Sequential
                } else {
                    VerifiedAccess::Candidates
                }
            }
        };
        let fingerprints_read = match access {
            VerifiedAccess::None => 0,
            VerifiedAccess::Sequential => self.read_sequential(&plan, &mut states)?,
            VerifiedAccess::Candidates => self.read_candidates(&plan, &mut states)?,
        };
        finish_batch(
            self.profile,
            self.count,
            states,
            plan.union,
            fingerprints_read,
            access,
        )
    }

    fn read_at(&mut self, first_id: usize, buffer: &mut [u8]) -> io::Result<()> {
        self.file.seek(SeekFrom::Start(
            self.fingerprint_offset + first_id as u64 * 256,
        ))?;
        self.file.read_exact(buffer)
    }

    /// Read every fingerprint in [`BLOCK_ENTRIES`]-sized sequential reads.
    fn read_sequential(
        &mut self,
        plan: &ReadPlan,
        states: &mut [QueryState<'_>],
    ) -> io::Result<usize> {
        if let Some(offsets) = &self.portable_offsets {
            use crate::search::persistence::read_snapshot_fingerprint;
            self.file.seek(SeekFrom::Start(offsets[0]))?;
            let mut reader = io::BufReader::new(&mut self.file);
            let mut hash = sha2::Sha256::default();
            for id in 0..self.count {
                let fp = read_snapshot_fingerprint(&mut reader, &mut hash, true)?;
                plan.score_fp(states, id, &fp);
            }
            return Ok(self.count);
        }
        let mut buffer = alloc_block()?;
        let mut start = 0usize;
        while start < self.count {
            let len = (self.count - start).min(BLOCK_ENTRIES);
            let block = &mut buffer[..len * 256];
            self.read_at(start, block)?;
            for (offset, bytes) in block.as_chunks::<256>().0.iter().enumerate() {
                plan.score(states, start + offset, bytes);
            }
            start += len;
        }
        Ok(self.count)
    }

    /// Read candidate IDs in ascending order. Consecutive candidates at most
    /// [`MAX_GAP_ENTRIES`] apart share one read of at most [`BLOCK_ENTRIES`].
    fn read_candidates(
        &mut self,
        plan: &ReadPlan,
        states: &mut [QueryState<'_>],
    ) -> io::Result<usize> {
        let mut ids = Vec::new();
        ids.try_reserve_exact(plan.union)
            .map_err(alloc_error("cannot allocate candidate list"))?;
        for (population, bucket) in self.buckets.iter().enumerate() {
            if !plan.accepts(population).is_empty() {
                ids.extend_from_slice(bucket);
            }
        }
        ids.sort_unstable();
        if let Some(offsets) = &self.portable_offsets {
            use crate::search::persistence::read_snapshot_fingerprint;
            let mut buffer = Vec::new();
            buffer
                .try_reserve_exact(BLOCK_ENTRIES * 257)
                .map_err(alloc_error("cannot allocate read buffer"))?;
            let mut rest = ids.as_slice();
            while let Some(&first) = rest.first() {
                let mut run = 1;
                while run < rest.len()
                    && ((rest[run] - rest[run - 1]) as usize) <= MAX_GAP_ENTRIES
                    && ((rest[run] - first) as usize) < BLOCK_ENTRIES
                {
                    run += 1;
                }
                let (group, tail) = rest.split_at(run);
                rest = tail;
                let start = offsets[first as usize];
                let end = offsets[group[group.len() - 1] as usize + 1];
                let size = usize::try_from(end - start)
                    .map_err(|_| io::Error::other("portable read size overflow"))?;
                buffer.resize(size, 0);
                self.file.seek(SeekFrom::Start(start))?;
                self.file.read_exact(&mut buffer)?;
                for &id in group {
                    let begin = (offsets[id as usize] - start) as usize;
                    let end = (offsets[id as usize + 1] - start) as usize;
                    let mut reader = &buffer[begin..end];
                    let fp =
                        read_snapshot_fingerprint(&mut reader, &mut sha2::Sha256::default(), true)?;
                    plan.score_fp(states, id as usize, &fp);
                }
            }
            return Ok(plan.union);
        }
        let mut buffer = alloc_block()?;
        let mut rest = ids.as_slice();
        while let Some(&first) = rest.first() {
            let mut run = 1;
            while run < rest.len()
                && ((rest[run] - rest[run - 1]) as usize) <= MAX_GAP_ENTRIES
                && ((rest[run] - first) as usize) < BLOCK_ENTRIES
            {
                run += 1;
            }
            let (group, tail) = rest.split_at(run);
            rest = tail;
            let last = group[group.len() - 1];
            let span = &mut buffer[..(last - first + 1) as usize * 256];
            self.read_at(first as usize, span)?;
            for &id in group {
                let at = (id - first) as usize * 256;
                plan.score(states, id as usize, &span[at..at + 256]);
            }
        }
        Ok(plan.union)
    }
}

struct CountingReader<R> {
    inner: R,
    position: u64,
}
impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.position = self
            .position
            .checked_add(n as u64)
            .ok_or_else(input_error("snapshot offset overflows"))?;
        Ok(n)
    }
}

struct QueryState<'a> {
    query: VerifiedQuery<'a>,
    count: u32,
    heap: BinaryHeap<Hit>,
    matches: usize,
    candidates: usize,
}

/// For each population, the queries whose Tanimoto upper bound
/// `min/max` can still reach their threshold, stored compactly: the queries
/// for population `p` are `members[starts[p]..starts[p + 1]]`.
struct ReadPlan {
    starts: Vec<u32>,
    members: Vec<u32>,
    union: usize,
}

fn upper_bound(query_count: u32, population: u32) -> f64 {
    let max = query_count.max(population);
    if max == 0 {
        1.0
    } else {
        f64::from(query_count.min(population)) / f64::from(max)
    }
}

impl ReadPlan {
    fn new(buckets: &[Vec<u32>], states: &mut [QueryState<'_>]) -> io::Result<Self> {
        let oom = || io::Error::other("cannot allocate read plan");
        let mut starts = Vec::new();
        starts
            .try_reserve_exact(buckets.len() + 1)
            .map_err(|_| oom())?;
        starts.push(0u32);
        let mut members = Vec::new();
        let mut union = 0usize;
        for (population, ids) in buckets.iter().enumerate() {
            let before = members.len();
            if !ids.is_empty() {
                for (index, state) in states.iter_mut().enumerate() {
                    if upper_bound(state.count, population as u32) >= state.query.threshold {
                        state.candidates += ids.len();
                        members.try_reserve(1).map_err(|_| oom())?;
                        members.push(index as u32);
                    }
                }
            }
            if members.len() > before {
                union += ids.len();
            }
            starts.push(u32::try_from(members.len()).map_err(|_| oom())?);
        }
        Ok(Self {
            starts,
            members,
            union,
        })
    }

    fn accepts(&self, population: usize) -> &[u32] {
        &self.members[self.starts[population] as usize..self.starts[population + 1] as usize]
    }

    /// Score one fingerprint for every query its population admits.
    fn score(&self, states: &mut [QueryState<'_>], id: usize, bytes: &[u8]) {
        let mut words = [0u64; 32];
        for (word, chunk) in words.iter_mut().zip(bytes.as_chunks::<8>().0) {
            *word = u64::from_le_bytes(*chunk);
        }
        let fp = BitVec2048::from_words(words);
        self.score_fp(states, id, &fp);
    }

    fn score_fp(&self, states: &mut [QueryState<'_>], id: usize, fp: &BitVec2048) {
        let population = fp.popcount();
        for &index in self.accepts(population as usize) {
            let state = &mut states[index as usize];
            let score =
                state
                    .query
                    .fingerprint
                    .tanimoto_with_counts_f64(fp, state.count, population);
            if score < state.query.threshold {
                continue;
            }
            state.matches += 1;
            let k = state.query.k;
            if k == 0 {
                continue;
            }
            let hit = Hit(id, score);
            if state.heap.len() < k {
                state.heap.push(hit);
            } else if state.heap.peek().is_some_and(|worst| hit < *worst) {
                state.heap.pop();
                state.heap.push(hit);
            }
        }
    }
}

fn alloc_block() -> io::Result<Vec<u8>> {
    let mut buffer = Vec::new();
    buffer
        .try_reserve_exact(BLOCK_ENTRIES * 256)
        .map_err(alloc_error("cannot allocate read buffer"))?;
    buffer.resize(BLOCK_ENTRIES * 256, 0);
    Ok(buffer)
}

fn finish_batch(
    profile: FpType,
    count: usize,
    states: Vec<QueryState<'_>>,
    union_candidates: usize,
    fingerprints_read: usize,
    access: VerifiedAccess,
) -> io::Result<VerifiedBatchReport> {
    let mut reports = Vec::new();
    let mut candidates_per_query = Vec::new();
    reports
        .try_reserve_exact(states.len())
        .map_err(alloc_error("cannot allocate reports"))?;
    candidates_per_query
        .try_reserve_exact(states.len())
        .map_err(alloc_error("cannot allocate candidates"))?;
    for state in states {
        let mut hits: Vec<_> = state
            .heap
            .into_iter()
            .map(|Hit(id, score)| (id, score))
            .collect();
        hits.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        reports.push(VerifiedSearchReport {
            profile,
            entries_indexed: count,
            matching_count: state.matches,
            hits,
        });
        candidates_per_query.push(state.candidates);
    }
    Ok(VerifiedBatchReport {
        reports,
        candidates_per_query,
        fingerprints_read,
        union_candidates,
        access,
    })
}
