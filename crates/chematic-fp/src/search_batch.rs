//! Bounded batches of independent exact fingerprint searches.
//!
//! Each query uses the existing index search path, including population and
//! parity screening. Results have the same IDs, scores and tie order as the
//! corresponding individual searches. This API does not combine index scans.
use crate::io_errors::{alloc_error, input_error};
use std::io;

use crate::bitvec::BitVec2048;
use crate::search::{PopulationSortedFingerprintIndex, PreparedFingerprintIndex};

/// Search configuration for one fingerprint in the index's profile.
#[derive(Debug, Clone, Copy)]
pub struct FingerprintQuery<'a> {
    pub fingerprint: &'a BitVec2048,
    pub threshold: f64,
    pub k: usize,
}

/// Caller-selected limits, checked for the entire batch before searching.
#[derive(Debug, Clone, Copy)]
pub struct BatchSearchLimits {
    pub max_queries: usize,
    pub max_results_per_query: usize,
    pub max_total_results: usize,
}

fn validate(queries: &[FingerprintQuery<'_>], limits: BatchSearchLimits) -> io::Result<()> {
    if queries.is_empty() || queries.len() > limits.max_queries {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "query count outside limit",
        ));
    }
    let mut total = 0usize;
    for q in queries {
        if !q.threshold.is_finite() || !(0.0..=1.0).contains(&q.threshold) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid threshold",
            ));
        }
        if q.k > limits.max_results_per_query {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "result limit exceeded",
            ));
        }
        total = total
            .checked_add(q.k)
            .ok_or_else(input_error("total result count overflows"))?;
    }
    if total > limits.max_total_results {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "total result limit exceeded",
        ));
    }
    Ok(())
}

/// Execute independent threshold queries against an insertion-order index.
pub fn search_prepared_batch(
    index: &PreparedFingerprintIndex,
    queries: &[FingerprintQuery<'_>],
    limits: BatchSearchLimits,
) -> io::Result<Vec<Vec<(usize, f64)>>> {
    search(queries, limits, |q| {
        index.search_fp_threshold(q.fingerprint, q.threshold, q.k)
    })
}

/// Execute independent threshold queries against a population-sorted index.
pub fn search_population_sorted_batch(
    index: &PopulationSortedFingerprintIndex,
    queries: &[FingerprintQuery<'_>],
    limits: BatchSearchLimits,
) -> io::Result<Vec<Vec<(usize, f64)>>> {
    search(queries, limits, |q| {
        index.search_fp_threshold(q.fingerprint, q.threshold, q.k)
    })
}

fn search(
    queries: &[FingerprintQuery<'_>],
    limits: BatchSearchLimits,
    run: impl Fn(&FingerprintQuery<'_>) -> Vec<(usize, f64)>,
) -> io::Result<Vec<Vec<(usize, f64)>>> {
    validate(queries, limits)?;
    let mut result = Vec::new();
    result
        .try_reserve_exact(queries.len())
        .map_err(alloc_error("cannot allocate batch results"))?;
    for q in queries {
        result.push(run(q));
    }
    Ok(result)
}
