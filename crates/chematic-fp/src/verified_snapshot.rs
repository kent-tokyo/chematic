//! Verified, private snapshot copies for repeated bounded-memory searches.
//!
//! Opening copies the input to an unnamed temporary file, verifies its full
//! checksum, and builds an in-memory population-to-ID index. The caller's
//! file can then be replaced or changed without changing the private copy.
//! This is an ephemeral search handle, not an authenticated or mmap database.
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::io::{self, Read, Seek, SeekFrom, Write};

use crate::bitvec::BitVec2048;
use crate::search::FpType;
use crate::snapshot_scan::{SnapshotScanOptions, scan_snapshot};

/// A private, verified snapshot and a compact index of bit populations.
///
/// Space is one temporary snapshot copy plus approximately four bytes per
/// indexed fingerprint, excluding allocator overhead. Opening needs multiple
/// full passes. Dropping the handle closes the temporary file.
pub struct VerifiedSnapshot {
    file: std::fs::File,
    profile: FpType,
    count: usize,
    fingerprint_offset: u64,
    buckets: Vec<Vec<u32>>,
}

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
    pub fingerprints_read: usize,
    pub matching_count: usize,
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
    /// Fingerprints read once for at least one query. This is not a physical
    /// disk-read count; the operating system may cache pages.
    pub fingerprints_read: usize,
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
            .checked_mul(256)
            .and_then(|n| n.checked_add(305))
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "snapshot limit overflows")
            })?;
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
                .map_err(|_| io::Error::other("cannot allocate population index"))?;
            buckets[population].push(id as u32);
        }
        Ok(Self {
            file,
            profile: expected_profile,
            count: verified.entries_scanned,
            fingerprint_offset,
            buckets,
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
        let query_count = query.popcount();
        let mut heap = BinaryHeap::new();
        heap.try_reserve(options.k.min(self.count))
            .map_err(|_| io::Error::other("cannot allocate results"))?;
        let mut stats = VerifiedSearchStats {
            population_candidates: 0,
            fingerprints_read: 0,
            matching_count: 0,
        };
        let mut bytes = [0u8; 256];
        for (population, ids) in self.buckets.iter().enumerate() {
            let max = query_count.max(population as u32);
            let upper = if max == 0 {
                1.0
            } else {
                f64::from(query_count.min(population as u32)) / f64::from(max)
            };
            if upper < options.threshold {
                continue;
            }
            stats.population_candidates += ids.len();
            for &id in ids {
                self.file.seek(SeekFrom::Start(
                    self.fingerprint_offset + u64::from(id) * 256,
                ))?;
                self.file.read_exact(&mut bytes)?;
                stats.fingerprints_read += 1;
                let mut words = [0u64; 32];
                for (word, chunk) in words.iter_mut().zip(bytes.as_chunks::<8>().0) {
                    *word = u64::from_le_bytes(*chunk);
                }
                let fp = BitVec2048::from_words(words);
                let score = query.tanimoto_with_counts_f64(&fp, query_count, population as u32);
                if score >= options.threshold {
                    stats.matching_count += 1;
                    if options.k > 0 {
                        let hit = Hit(id as usize, score);
                        if heap.len() < options.k {
                            heap.push(hit);
                        } else if heap.peek().is_some_and(|worst| hit < *worst) {
                            heap.pop();
                            heap.push(hit);
                        }
                    }
                }
            }
        }
        let mut hits: Vec<_> = heap.into_iter().map(|Hit(id, score)| (id, score)).collect();
        hits.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        Ok((
            VerifiedSearchReport {
                profile: self.profile,
                entries_indexed: self.count,
                matching_count: stats.matching_count,
                hits,
            },
            stats,
        ))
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
            total = total.checked_add(q.k).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "total result count overflows")
            })?;
        }
        if total > limits.max_total_results {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "total result count exceeds limit",
            ));
        }
        let mut states = Vec::new();
        states
            .try_reserve_exact(queries.len())
            .map_err(|_| io::Error::other("cannot allocate query state"))?;
        for q in queries {
            let mut heap = BinaryHeap::new();
            heap.try_reserve(q.k.min(self.count))
                .map_err(|_| io::Error::other("cannot allocate results"))?;
            states.push((q.fingerprint.popcount(), heap, 0usize, 0usize));
        }
        let mut fingerprints_read = 0usize;
        let mut bytes = [0u8; 256];
        let mut eligible = Vec::new();
        eligible
            .try_reserve_exact(queries.len())
            .map_err(|_| io::Error::other("cannot allocate eligibility"))?;
        for (population, ids) in self.buckets.iter().enumerate() {
            eligible.clear();
            for (q, (query_count, _, _, candidates)) in queries.iter().zip(&mut states) {
                let max = (*query_count).max(population as u32);
                let upper = if max == 0 {
                    1.0
                } else {
                    f64::from((*query_count).min(population as u32)) / f64::from(max)
                };
                let accepted = upper >= q.threshold;
                if accepted {
                    *candidates += ids.len();
                }
                eligible.push(accepted);
            }
            if !eligible.iter().any(|&accepted| accepted) {
                continue;
            }
            for &id in ids {
                self.file.seek(SeekFrom::Start(
                    self.fingerprint_offset + u64::from(id) * 256,
                ))?;
                self.file.read_exact(&mut bytes)?;
                fingerprints_read += 1;
                let mut words = [0u64; 32];
                for (word, chunk) in words.iter_mut().zip(bytes.as_chunks::<8>().0) {
                    *word = u64::from_le_bytes(*chunk);
                }
                let fp = BitVec2048::from_words(words);
                for ((q, (query_count, heap, matches, _)), &accepted) in
                    queries.iter().zip(&mut states).zip(&eligible)
                {
                    if !accepted {
                        continue;
                    }
                    let score = q.fingerprint.tanimoto_with_counts_f64(
                        &fp,
                        *query_count,
                        population as u32,
                    );
                    if score >= q.threshold {
                        *matches += 1;
                        if q.k > 0 {
                            let hit = Hit(id as usize, score);
                            if heap.len() < q.k {
                                heap.push(hit);
                            } else if heap.peek().is_some_and(|worst| hit < *worst) {
                                heap.pop();
                                heap.push(hit);
                            }
                        }
                    }
                }
            }
        }
        let mut reports = Vec::new();
        let mut candidates_per_query = Vec::new();
        reports
            .try_reserve_exact(states.len())
            .map_err(|_| io::Error::other("cannot allocate reports"))?;
        candidates_per_query
            .try_reserve_exact(states.len())
            .map_err(|_| io::Error::other("cannot allocate candidates"))?;
        for (_, heap, matching_count, candidates) in states {
            let mut hits: Vec<_> = heap.into_iter().map(|Hit(id, score)| (id, score)).collect();
            hits.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            reports.push(VerifiedSearchReport {
                profile: self.profile,
                entries_indexed: self.count,
                matching_count,
                hits,
            });
            candidates_per_query.push(candidates);
        }
        Ok(VerifiedBatchReport {
            reports,
            candidates_per_query,
            fingerprints_read,
        })
    }
}
