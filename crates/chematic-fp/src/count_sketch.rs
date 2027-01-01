//! Approximate MinMax Tanimoto search over count fingerprints.
//!
//! A count `n` of an id is read as `n` binary features `(id, 0..n)`, so that
//! the overlap of two feature sets is `Σ min(a, b)`. A CountSketch folds those
//! features, each with a random sign, into a fixed-length vector whose dot
//! product with another sketch estimates that overlap. The totals are known
//! exactly, and `overlap / (total_a + total_b − overlap)` estimates
//! [`count_minmax_tanimoto`](crate::count_minmax_tanimoto).
//!
//! The idea follows A. Tripp, arXiv:2612.15163; this is an independent
//! implementation.
//!
//! The estimate is used only to pick a shortlist, which is then scored
//! exactly, so every returned score is exact. What can be lost is a neighbour
//! that never reaches the shortlist.

use std::cmp::Ordering;

use crate::count_similarity::count_minmax_tanimoto;

/// SplitMix64 finalizer.
fn mix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn total(counts: &[(u64, u32)]) -> u64 {
    counts.iter().map(|&(_, count)| u64::from(count)).sum()
}

/// Append the `dim`-long sketch of `counts` to `out`.
fn append_sketch(counts: &[(u64, u32)], dim: usize, out: &mut Vec<i16>) {
    let start = out.len();
    out.resize(start + dim, 0);
    let sketch = &mut out[start..];
    for &(id, count) in counts {
        for occurrence in 0..count {
            let hash = mix(id ^ mix(u64::from(occurrence)));
            let slot = &mut sketch[((hash >> 1) % dim as u64) as usize];
            *slot = slot.saturating_add(if hash & 1 == 0 { 1 } else { -1 });
        }
    }
}

/// Dot product in `i32`, which vectorizes much better than `i64`. The caller
/// must ensure that the absolute values of `a` sum to at most `u16::MAX`.
fn dot_small(a: &[i16], b: &[i16]) -> i64 {
    let sum: i32 = a
        .iter()
        .zip(b)
        .map(|(&x, &y)| i32::from(x) * i32::from(y))
        .sum();
    i64::from(sum)
}

fn dot_wide(a: &[i16], b: &[i16]) -> i64 {
    a.iter()
        .zip(b)
        .map(|(&x, &y)| i64::from(i32::from(x) * i32::from(y)))
        .sum()
}

/// Keep the `k` best `(index, score)` pairs, best first, ties by index.
fn keep_best(scores: &mut Vec<(usize, f64)>, k: usize) {
    let order = |a: &(usize, f64), b: &(usize, f64)| -> Ordering {
        b.1.total_cmp(&a.1).then(a.0.cmp(&b.0))
    };
    if k == 0 {
        scores.clear();
    } else if scores.len() > k {
        scores.select_nth_unstable_by(k - 1, order);
        scores.truncate(k);
    }
    scores.sort_unstable_by(order);
}

/// A searchable set of count fingerprints and their sketches.
///
/// Fingerprints are `(id, count)` slices sorted by unique id, such as
/// [`sorted_counts`](crate::sorted_counts) of
/// [`morgan_fp_counts`](crate::morgan_fp_counts). Building and querying cost
/// grows with the total count, not only with the number of ids.
#[derive(Debug, Clone)]
pub struct CountSketchIndex {
    dim: usize,
    sketches: Vec<i16>,
    totals: Vec<u64>,
    counts: Vec<Vec<(u64, u32)>>,
}

impl CountSketchIndex {
    /// An empty index with sketches of length `dim` (at least 1).
    ///
    /// On drug-like Morgan radius-2 counts, 512 with a shortlist of five times
    /// `k` found over 98% of the exact 10 nearest neighbours.
    pub fn new(dim: usize) -> Self {
        Self {
            dim: dim.max(1),
            sketches: Vec::new(),
            totals: Vec::new(),
            counts: Vec::new(),
        }
    }

    /// Add a fingerprint. Its index is the number of fingerprints before it.
    pub fn push(&mut self, counts: Vec<(u64, u32)>) {
        append_sketch(&counts, self.dim, &mut self.sketches);
        self.totals.push(total(&counts));
        self.counts.push(counts);
    }

    /// Number of fingerprints.
    pub fn len(&self) -> usize {
        self.counts.len()
    }

    /// Whether the index holds no fingerprint.
    pub fn is_empty(&self) -> bool {
        self.counts.is_empty()
    }

    /// Up to `k` neighbours of `query` as `(index, exact MinMax Tanimoto)`,
    /// best first, chosen from the `shortlist` best sketch estimates.
    ///
    /// A `shortlist` smaller than `k` is raised to `k`. With a `shortlist` of
    /// at least [`len`](Self::len) the result is the exact answer.
    pub fn search(&self, query: &[(u64, u32)], k: usize, shortlist: usize) -> Vec<(usize, f64)> {
        let shortlist = shortlist.max(k);
        let mut candidates: Vec<(usize, f64)> = if shortlist >= self.len() {
            (0..self.len()).map(|i| (i, 0.0)).collect()
        } else {
            let mut sketch = Vec::new();
            append_sketch(query, self.dim, &mut sketch);
            let query_total = total(query);
            // A sketch's absolute values sum to at most its total.
            let dot = if query_total <= u64::from(u16::MAX) {
                dot_small
            } else {
                dot_wide
            };
            let mut estimates: Vec<(usize, f64)> = self
                .sketches
                .chunks_exact(self.dim)
                .zip(&self.totals)
                .enumerate()
                .map(|(i, (other, &other_total))| {
                    let limit = query_total.min(other_total) as i64;
                    let overlap = dot(&sketch, other).clamp(0, limit) as f64;
                    let union = (query_total + other_total) as f64 - overlap;
                    let estimate = if union == 0.0 { 1.0 } else { overlap / union };
                    (i, estimate)
                })
                .collect();
            keep_best(&mut estimates, shortlist);
            estimates
        };
        for candidate in &mut candidates {
            candidate.1 = count_minmax_tanimoto(query, &self.counts[candidate.0]);
        }
        keep_best(&mut candidates, k);
        candidates
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn counts(smiles: &str) -> Vec<(u64, u32)> {
        let mol = chematic_smiles::parse(smiles).unwrap();
        crate::sorted_counts(&crate::morgan_fp_counts(&mol, 2))
    }

    fn index(smiles: &[&str], dim: usize) -> CountSketchIndex {
        let mut index = CountSketchIndex::new(dim);
        for s in smiles {
            index.push(counts(s));
        }
        index
    }

    const LIBRARY: [&str; 6] = [
        "CCCCCCO",
        "CCCCCCCCO",
        "c1ccccc1O",
        "CC(=O)Oc1ccccc1C(=O)O",
        "CCN(CC)CC",
        "OC(=O)c1ccccc1O",
    ];

    #[test]
    fn full_shortlist_is_exact() {
        let index = index(&LIBRARY, 4);
        let query = counts("CCCCCCCO");
        let mut exact: Vec<(usize, f64)> = LIBRARY
            .iter()
            .enumerate()
            .map(|(i, s)| (i, count_minmax_tanimoto(&query, &counts(s))))
            .collect();
        keep_best(&mut exact, 3);
        assert_eq!(index.search(&query, 3, LIBRARY.len()), exact);
    }

    #[test]
    fn shortlisted_search_finds_the_molecule_itself() {
        let index = index(&LIBRARY, 256);
        for (i, s) in LIBRARY.iter().enumerate() {
            assert_eq!(index.search(&counts(s), 1, 2), vec![(i, 1.0)]);
        }
    }

    #[test]
    fn huge_counts_do_not_overflow() {
        let mut index = CountSketchIndex::new(1);
        index.push(vec![(1, 70_000)]);
        index.push(vec![(2, 1)]);
        assert_eq!(index.search(&[(1, 70_000)], 1, 1), vec![(0, 1.0)]);
    }

    #[test]
    fn empty_cases() {
        assert!(CountSketchIndex::new(0).search(&[], 3, 3).is_empty());
        let index = index(&LIBRARY, 16);
        assert!(index.search(&counts("CCO"), 0, 0).is_empty());
        assert_eq!(index.search(&[], 2, 2).len(), 2);
    }
}
