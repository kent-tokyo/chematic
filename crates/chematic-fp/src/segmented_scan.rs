//! Exact, bounded-result scans over an ordered collection of snapshot streams.
//!
//! All segments are verified before results are returned. This is a sequential
//! scan, not a memory map: every invocation reads and hashes all snapshots.
//! Global IDs are offsets into the caller-supplied segment order. The snapshot
//! checksum detects corruption, but does not authenticate data or the order.
use crate::io_errors::{alloc_error, input_error};
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;

use crate::bitvec::BitVec2048;
use crate::search::FpType;
use crate::snapshot_scan::{SnapshotScanOptions, scan_snapshot_batch};

#[path = "segmented_manifest.rs"]
pub mod manifest;

/// Caller-controlled bounds for a segmented scan.
#[derive(Debug, Clone, Copy)]
pub struct SegmentedScanOptions {
    pub threshold: f64,
    pub k: usize,
    pub max_entries: usize,
    pub max_results: usize,
    pub max_segments: usize,
    pub max_queries: usize,
    pub max_total_results: usize,
}

/// Matches for one query, ordered by decreasing score and then increasing ID.
#[derive(Debug, Clone, PartialEq)]
pub struct SegmentedQueryReport {
    pub matching_count: usize,
    pub hits: Vec<(usize, f64)>,
}

/// Verified aggregate statistics and results in query order.
#[derive(Debug, Clone, PartialEq)]
pub struct SegmentedScanReport {
    pub profile: FpType,
    pub entries_scanned: usize,
    pub segment_lengths: Vec<usize>,
    pub queries: Vec<SegmentedQueryReport>,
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
fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}

fn validate_scan_options(query_count: usize, options: &SegmentedScanOptions) -> io::Result<()> {
    if query_count == 0 || query_count > options.max_queries {
        return Err(invalid("query count outside limit"));
    }
    if options.max_segments == 0 {
        return Err(invalid("segment count outside limit"));
    }
    if !options.threshold.is_finite() || !(0.0..=1.0).contains(&options.threshold) {
        return Err(invalid("invalid threshold"));
    }
    if options.k > options.max_results {
        return Err(invalid("result limit exceeded"));
    }
    if query_count
        .checked_mul(options.k)
        .filter(|n| *n <= options.max_total_results)
        .is_none()
    {
        return Err(invalid("total result limit exceeded"));
    }
    Ok(())
}

/// Offset one segment's hits to global IDs and keep the best `k` in `heap`.
fn merge_hits(
    heap: &mut BinaryHeap<Hit>,
    hits: Vec<(usize, f64)>,
    offset: usize,
    k: usize,
) -> io::Result<()> {
    for (id, score) in hits {
        let hit = Hit(
            offset
                .checked_add(id)
                .ok_or_else(input_error("global ID overflow"))?,
            score,
        );
        if heap.len() < k {
            heap.try_reserve(1)
                .map_err(alloc_error("cannot allocate results"))?;
            heap.push(hit);
        } else if heap.peek().is_some_and(|worst| hit < *worst) {
            heap.pop();
            heap.push(hit);
        }
    }
    Ok(())
}

/// Search streams in their supplied order, reading each exactly once for all queries.
///
/// A segment must be a complete, independently valid snapshot of `profile`.
/// Results are withheld on any input or checksum failure. Empty segment lists
/// and empty query lists are rejected; empty snapshots are allowed. `k == 0`
/// still verifies all inputs and counts matches. All queries share threshold
/// and k. The caller is responsible for the identity and order of segments.
/// Memory is O(queries * k + segments), in addition to the scan buffers.
pub fn scan_segments<R: Read, I: IntoIterator<Item = io::Result<R>>>(
    streams: I,
    profile: FpType,
    queries: &[BitVec2048],
    options: SegmentedScanOptions,
) -> io::Result<SegmentedScanReport> {
    validate_scan_options(queries.len(), &options)?;
    let mut heaps: Vec<BinaryHeap<Hit>> = Vec::new();
    heaps
        .try_reserve_exact(queries.len())
        .map_err(alloc_error("cannot allocate queries"))?;
    heaps.resize_with(queries.len(), BinaryHeap::new);
    let mut counts = vec![0usize; queries.len()];
    let mut lengths = Vec::new();
    let mut total = 0usize;
    for (segment, stream) in streams.into_iter().enumerate() {
        if lengths.len() >= options.max_segments {
            return Err(invalid("segment count exceeds limit"));
        }
        let input = stream
            .map_err(|error| io::Error::new(error.kind(), format!("segment {segment}: {error}")))?;
        let reports = scan_snapshot_batch(
            input,
            profile,
            queries,
            SnapshotScanOptions {
                threshold: options.threshold,
                k: options.k,
                max_entries: options.max_entries - total,
                max_results: options.max_results,
            },
            options.max_queries,
            options.max_total_results,
        )
        .map_err(|error| io::Error::new(error.kind(), format!("segment {segment}: {error}")))?;
        let count = reports[0].entries_scanned;
        lengths
            .try_reserve(1)
            .map_err(alloc_error("cannot allocate segment lengths"))?;
        lengths.push(count);
        for (i, report) in reports.into_iter().enumerate() {
            counts[i] = counts[i]
                .checked_add(report.matching_count)
                .ok_or_else(input_error("match count overflow"))?;
            merge_hits(&mut heaps[i], report.hits, total, options.k)?;
        }
        total = total
            .checked_add(count)
            .ok_or_else(input_error("entry count overflow"))?;
    }
    if lengths.is_empty() {
        return Err(invalid("no segments"));
    }
    let reports = heaps
        .into_iter()
        .zip(counts)
        .map(|(heap, matching_count)| {
            let mut hits: Vec<_> = heap.into_iter().map(|Hit(id, score)| (id, score)).collect();
            hits.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            SegmentedQueryReport {
                matching_count,
                hits,
            }
        })
        .collect();
    Ok(SegmentedScanReport {
        profile,
        entries_scanned: total,
        segment_lengths: lengths,
        queries: reports,
    })
}

/// Open files lazily in order and search them with buffered reads.
/// Segment paths are not canonicalized or authenticated; duplicates are
/// intentionally treated as distinct segments.
pub fn scan_segment_files<P: AsRef<Path>>(
    paths: &[P],
    profile: FpType,
    queries: &[BitVec2048],
    options: SegmentedScanOptions,
) -> io::Result<SegmentedScanReport> {
    if paths.len() > options.max_segments {
        return Err(invalid("segment count exceeds limit"));
    }
    scan_segments(
        paths
            .iter()
            .map(|path| File::open(path).map(BufReader::new)),
        profile,
        queries,
        options,
    )
}
