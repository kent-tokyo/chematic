//! Bounded-memory sequential searches over versioned fingerprint snapshots.
//!
//! This is a scan of the `CHFPIDX1`, `CHFPIDX2` and `CHFPIDX3` snapshot formats, not a memory map or a
//! persistent database. Fingerprints remain on the input stream and only the
//! best `k` hits are retained. Every query rereads and hashes the full input;
//! checksums detect accidental corruption but do not authenticate the source.
use crate::io_errors::{alloc_error, input_error};
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::io::{self, Read};

use sha2::{Digest, Sha256};

use crate::bitvec::BitVec2048;
use crate::search::FpType;

use crate::search::persistence::{
    read_compatible_snapshot_header, read_snapshot_fingerprint, verify_snapshot_end,
};

/// Resource and query limits for an exact Tanimoto scan.
#[derive(Debug, Clone, Copy)]
pub struct SnapshotScanOptions {
    /// Inclusive Tanimoto threshold, finite and within [0, 1].
    pub threshold: f64,
    /// Maximum returned hits. A value of zero still verifies the entire stream.
    pub k: usize,
    /// Maximum allowed input fingerprints, checked before allocating results.
    pub max_entries: usize,
    /// Maximum permitted value of `k`, controlled by the caller.
    pub max_results: usize,
}

/// A verified scan result, with IDs in the snapshot's insertion order domain.
#[derive(Debug, Clone, PartialEq)]
pub struct SnapshotScanReport {
    pub profile: FpType,
    pub entries_scanned: usize,
    /// Number of threshold matches before truncation to `k`.
    pub matching_count: usize,
    /// Sorted by descending similarity, then ascending insertion-order ID.
    pub hits: Vec<(usize, f64)>,
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

// The largest heap item is the worst retained hit: lower score first, then
// higher insertion index. Scores are finite by construction.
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

/// Scan a finite snapshot stream and return results only after verifying it.
///
/// `expected_profile` must describe how the caller constructed `query`; this
/// function cannot validate the provenance of the query bits. The stream's compatibility metadata and profile must match. Input is read through EOF to
/// validate the checksum and reject trailing bytes even when `k == 0`.
/// Runtime is O(entries * fingerprint width + matches * log(max(k, 1))); memory is
/// O(min(k, entries)). For files, use a buffered reader. Concurrent or
/// adversarial replacement is not authenticated by the unkeyed checksum.
pub fn scan_snapshot<R: Read>(
    input: R,
    expected_profile: FpType,
    query: &BitVec2048,
    options: SnapshotScanOptions,
) -> io::Result<SnapshotScanReport> {
    let query = SnapshotQuery {
        fingerprint: query,
        threshold: options.threshold,
        k: options.k,
    };
    let (mut reports, _) = scan_snapshot_inner::<_, false>(
        input,
        expected_profile,
        &[query],
        options.max_entries,
        options.max_results,
    )?;
    Ok(reports.remove(0))
}

/// Search several query fingerprints with a single verified pass.
///
/// Queries all use the same profile, threshold and `k`. The caller separately
/// bounds the number of queries and the total requested result slots. All
/// reports are withheld if the stream fails verification. Empty query lists
/// are rejected. Memory is O(queries * min(k, entries) + queries); runtime
/// scales with entries times queries. No index or query metadata is inferred.
pub fn scan_snapshot_batch<R: Read>(
    input: R,
    expected_profile: FpType,
    queries: &[BitVec2048],
    options: SnapshotScanOptions,
    max_queries: usize,
    max_total_results: usize,
) -> io::Result<Vec<SnapshotScanReport>> {
    if queries.is_empty() || queries.len() > max_queries {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "query count outside limit",
        ));
    }
    let requested = queries
        .len()
        .checked_mul(options.k)
        .ok_or_else(input_error("total result count overflows"))?;
    if requested > max_total_results {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "total result count exceeds limit",
        ));
    }
    let mut requests = Vec::new();
    requests
        .try_reserve_exact(queries.len())
        .map_err(alloc_error("cannot allocate queries"))?;
    requests.extend(queries.iter().map(|fingerprint| SnapshotQuery {
        fingerprint,
        threshold: options.threshold,
        k: options.k,
    }));
    scan_snapshot_inner::<_, false>(
        input,
        expected_profile,
        &requests,
        options.max_entries,
        options.max_results,
    )
    .map(|(reports, _)| reports)
}

/// One query in a mixed snapshot scan. All fingerprints must use the profile
/// specified for the scan; thresholds and result limits may differ.
#[derive(Debug, Clone, Copy)]
pub struct SnapshotQuery<'a> {
    pub fingerprint: &'a BitVec2048,
    pub threshold: f64,
    pub k: usize,
}

/// Resource limits for a mixed snapshot scan.
#[derive(Debug, Clone, Copy)]
pub struct SnapshotMixedLimits {
    pub max_entries: usize,
    pub max_queries: usize,
    pub max_results_per_query: usize,
    pub max_total_results: usize,
}

/// Search several queries with independent thresholds and result limits in
/// one verified pass. No partial results are returned on any checksum or I/O
/// failure. Result order follows query order and each result preserves the
/// same score and tie ordering as [`scan_snapshot`].
pub fn scan_snapshot_mixed<R: Read>(
    input: R,
    expected_profile: FpType,
    queries: &[SnapshotQuery<'_>],
    limits: SnapshotMixedLimits,
) -> io::Result<Vec<SnapshotScanReport>> {
    validate_mixed_limits(queries, limits)?;
    scan_snapshot_inner::<_, false>(
        input,
        expected_profile,
        queries,
        limits.max_entries,
        limits.max_results_per_query,
    )
    .map(|(reports, _)| reports)
}

/// Work performed for one query during a snapshot scan.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SnapshotScanStats {
    /// Fingerprints read from the verified snapshot.
    pub entries: usize,
    /// Fingerprints excluded by the population bound.
    pub population_rejected: usize,
    /// Fingerprints scored using all original bits.
    pub exact_comparisons: usize,
    /// Exact scores meeting the inclusive threshold, before top-k truncation.
    pub matches: usize,
}

/// As [`scan_snapshot_mixed`], with per-query work counts. Statistics and
/// hits are returned only after the entire input passes checksum validation.
pub fn scan_snapshot_mixed_with_stats<R: Read>(
    input: R,
    expected_profile: FpType,
    queries: &[SnapshotQuery<'_>],
    limits: SnapshotMixedLimits,
) -> io::Result<(Vec<SnapshotScanReport>, Vec<SnapshotScanStats>)> {
    validate_mixed_limits(queries, limits)?;
    scan_snapshot_inner::<_, true>(
        input,
        expected_profile,
        queries,
        limits.max_entries,
        limits.max_results_per_query,
    )
}

fn validate_mixed_limits(
    queries: &[SnapshotQuery<'_>],
    limits: SnapshotMixedLimits,
) -> io::Result<()> {
    if queries.is_empty() || queries.len() > limits.max_queries {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "query count outside limit",
        ));
    }
    let requested = queries
        .iter()
        .try_fold(0usize, |sum, query| sum.checked_add(query.k))
        .ok_or_else(input_error("total result count overflows"))?;
    if requested > limits.max_total_results {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "total result count exceeds limit",
        ));
    }
    Ok(())
}

fn validate_scan_queries(queries: &[SnapshotQuery<'_>], max_results: usize) -> io::Result<()> {
    for query in queries {
        if !query.threshold.is_finite() || !(0.0..=1.0).contains(&query.threshold) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid similarity threshold",
            ));
        }
        if query.k > max_results {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "requested result limit exceeds maximum",
            ));
        }
    }
    Ok(())
}

/// Per-query running state: query population, matches, best hits, rejections.
struct ScanState {
    query_count: u32,
    matching_count: usize,
    best: BinaryHeap<Hit>,
    population_rejected: usize,
}

fn push_bounded(best: &mut BinaryHeap<Hit>, k: usize, hit: Hit) {
    if best.len() < k {
        best.push(hit);
    } else if best.peek().is_some_and(|worst| hit < *worst) {
        best.pop();
        best.push(hit);
    }
}

fn score_entry<const COLLECT_STATS: bool>(
    queries: &[SnapshotQuery<'_>],
    searches: &mut [ScanState],
    index: usize,
    fp: &BitVec2048,
) {
    let fp_count = fp.popcount();
    for (query, state) in queries.iter().zip(searches) {
        // The maximum Tanimoto for two populations is min/max. The
        // all-zero pair follows BitVec2048's empty-set score of 1.0.
        if query.threshold > 0.0 {
            let max_count = state.query_count.max(fp_count);
            let upper_bound = if max_count == 0 {
                1.0
            } else {
                f64::from(state.query_count.min(fp_count)) / f64::from(max_count)
            };
            if upper_bound < query.threshold {
                if COLLECT_STATS {
                    state.population_rejected += 1;
                }
                continue;
            }
        }
        let score = query
            .fingerprint
            .tanimoto_with_counts_f64(fp, state.query_count, fp_count);
        if score >= query.threshold {
            state.matching_count += 1;
            if query.k > 0 {
                push_bounded(&mut state.best, query.k, Hit(index, score));
            }
        }
    }
}

fn finish_scan<const COLLECT_STATS: bool>(
    profile: FpType,
    count: usize,
    searches: Vec<ScanState>,
) -> io::Result<(Vec<SnapshotScanReport>, Vec<SnapshotScanStats>)> {
    let mut reports = Vec::new();
    reports
        .try_reserve_exact(searches.len())
        .map_err(alloc_error("cannot allocate reports"))?;
    let mut stats = Vec::new();
    if COLLECT_STATS {
        stats
            .try_reserve_exact(searches.len())
            .map_err(alloc_error("cannot allocate stats"))?;
    }
    for state in searches {
        if COLLECT_STATS {
            stats.push(SnapshotScanStats {
                entries: count,
                population_rejected: state.population_rejected,
                exact_comparisons: count - state.population_rejected,
                matches: state.matching_count,
            });
        }
        let mut hits = Vec::new();
        hits.try_reserve_exact(state.best.len())
            .map_err(alloc_error("cannot allocate result list"))?;
        hits.extend(
            state
                .best
                .into_iter()
                .map(|Hit(index, score)| (index, score)),
        );
        hits.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        reports.push(SnapshotScanReport {
            profile,
            entries_scanned: count,
            matching_count: state.matching_count,
            hits,
        });
    }
    Ok((reports, stats))
}

fn scan_snapshot_inner<R: Read, const COLLECT_STATS: bool>(
    mut input: R,
    expected_profile: FpType,
    queries: &[SnapshotQuery<'_>],
    max_entries: usize,
    max_results: usize,
) -> io::Result<(Vec<SnapshotScanReport>, Vec<SnapshotScanStats>)> {
    validate_scan_queries(queries, max_results)?;
    let mut hash = Sha256::new();
    let (profile, count, portable, _) =
        read_compatible_snapshot_header(&mut input, &mut hash, max_entries, None)?;
    if profile != expected_profile {
        return Err(invalid("fingerprint profile differs from query profile"));
    }
    let mut searches = Vec::new();
    searches
        .try_reserve_exact(queries.len())
        .map_err(alloc_error("cannot allocate search states"))?;
    for query in queries {
        let mut best = BinaryHeap::<Hit>::new();
        best.try_reserve(query.k.min(count))
            .map_err(alloc_error("cannot allocate result heap"))?;
        searches.push(ScanState {
            query_count: query.fingerprint.popcount(),
            matching_count: 0,
            best,
            population_rejected: 0,
        });
    }
    for index in 0..count {
        let fingerprint = read_snapshot_fingerprint(&mut input, &mut hash, portable)?;
        score_entry::<COLLECT_STATS>(queries, &mut searches, index, &fingerprint);
    }
    verify_snapshot_end(&mut input, hash)?;
    finish_scan::<COLLECT_STATS>(profile, count, searches)
}

/// Search multiple fingerprints from a snapshot file with buffered I/O.
#[cfg(not(target_arch = "wasm32"))]
pub fn scan_snapshot_batch_file(
    path: &std::path::Path,
    expected_profile: FpType,
    queries: &[BitVec2048],
    options: SnapshotScanOptions,
    max_queries: usize,
    max_total_results: usize,
) -> io::Result<Vec<SnapshotScanReport>> {
    scan_snapshot_batch(
        std::io::BufReader::new(std::fs::File::open(path)?),
        expected_profile,
        queries,
        options,
        max_queries,
        max_total_results,
    )
}

/// Scan a snapshot file with buffered I/O; the file is not loaded into RAM.
#[cfg(not(target_arch = "wasm32"))]
pub fn scan_snapshot_file(
    path: &std::path::Path,
    expected_profile: FpType,
    query: &BitVec2048,
    options: SnapshotScanOptions,
) -> io::Result<SnapshotScanReport> {
    scan_snapshot(
        std::io::BufReader::new(std::fs::File::open(path)?),
        expected_profile,
        query,
        options,
    )
}

/// Search mixed queries from a buffered snapshot file.
#[cfg(not(target_arch = "wasm32"))]
pub fn scan_snapshot_mixed_file(
    path: &std::path::Path,
    expected_profile: FpType,
    queries: &[SnapshotQuery<'_>],
    limits: SnapshotMixedLimits,
) -> io::Result<Vec<SnapshotScanReport>> {
    scan_snapshot_mixed(
        std::io::BufReader::new(std::fs::File::open(path)?),
        expected_profile,
        queries,
        limits,
    )
}

/// Search mixed queries from a buffered file and return per-query work counts.
#[cfg(not(target_arch = "wasm32"))]
pub fn scan_snapshot_mixed_with_stats_file(
    path: &std::path::Path,
    expected_profile: FpType,
    queries: &[SnapshotQuery<'_>],
    limits: SnapshotMixedLimits,
) -> io::Result<(Vec<SnapshotScanReport>, Vec<SnapshotScanStats>)> {
    scan_snapshot_mixed_with_stats(
        std::io::BufReader::new(std::fs::File::open(path)?),
        expected_profile,
        queries,
        limits,
    )
}
