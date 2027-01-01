//! Exact similarity between sparse count fingerprints.
//!
//! This is the reference that approximate count methods (sketches, binary
//! encodings) are measured against. Counts are given either as `(id, count)`
//! slices sorted by unique id, the shape the `*_sparse_counts` functions
//! return, or as the map [`crate::morgan_fp_counts`] returns.
//!
//! Two empty fingerprints have similarity `1.0`, as for
//! [`crate::BitVec2048::tanimoto`].

use std::cmp::Ordering;

use rustc_hash::FxHashMap;

/// Sums over two count vectors from which both coefficients follow.
#[derive(Default)]
struct Sums {
    /// `Σ min(a, b)`
    min: u64,
    /// `Σ max(a, b)`
    max: u64,
    /// `Σ a·b`
    dot: u128,
    /// `Σ a²`
    a_sq: u128,
    /// `Σ b²`
    b_sq: u128,
}

impl Sums {
    fn add(&mut self, a: u32, b: u32) {
        self.min += u64::from(a.min(b));
        self.max += u64::from(a.max(b));
        self.dot += u128::from(a) * u128::from(b);
        self.a_sq += u128::from(a) * u128::from(a);
        self.b_sq += u128::from(b) * u128::from(b);
    }

    fn minmax(&self) -> f64 {
        if self.max == 0 {
            1.0
        } else {
            self.min as f64 / self.max as f64
        }
    }

    fn dot_tanimoto(&self) -> f64 {
        let denominator = self.a_sq + self.b_sq - self.dot;
        if denominator == 0 {
            1.0
        } else {
            self.dot as f64 / denominator as f64
        }
    }
}

fn merge<K: Ord>(a: &[(K, u32)], b: &[(K, u32)]) -> Sums {
    debug_assert!(a.windows(2).all(|w| w[0].0 < w[1].0));
    debug_assert!(b.windows(2).all(|w| w[0].0 < w[1].0));

    let mut sums = Sums::default();
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            Ordering::Less => {
                sums.add(a[i].1, 0);
                i += 1;
            }
            Ordering::Greater => {
                sums.add(0, b[j].1);
                j += 1;
            }
            Ordering::Equal => {
                sums.add(a[i].1, b[j].1);
                i += 1;
                j += 1;
            }
        }
    }
    for &(_, count) in &a[i..] {
        sums.add(count, 0);
    }
    for &(_, count) in &b[j..] {
        sums.add(0, count);
    }
    sums
}

/// MinMax (Ruzicka) Tanimoto, `Σ min(a, b) / Σ max(a, b)`.
///
/// This is the Tanimoto that RDKit computes for a `SparseIntVect`. On 0/1
/// counts it equals the binary Tanimoto.
///
/// Each slice must be sorted by id with no id repeated.
pub fn count_minmax_tanimoto<K: Ord>(a: &[(K, u32)], b: &[(K, u32)]) -> f64 {
    merge(a, b).minmax()
}

/// Dot-product (continuous) Tanimoto, `a·b / (|a|² + |b|² − a·b)`.
///
/// Each slice must be sorted by id with no id repeated.
pub fn count_dot_tanimoto<K: Ord>(a: &[(K, u32)], b: &[(K, u32)]) -> f64 {
    merge(a, b).dot_tanimoto()
}

/// The `(id, count)` pairs of a count map, sorted by id with zero counts
/// dropped, ready for repeated comparison.
pub fn sorted_counts(counts: &FxHashMap<u64, u32>) -> Vec<(u64, u32)> {
    let mut pairs: Vec<(u64, u32)> = counts
        .iter()
        .filter(|&(_, &count)| count > 0)
        .map(|(&id, &count)| (id, count))
        .collect();
    pairs.sort_unstable_by_key(|&(id, _)| id);
    pairs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hand_computed_values() {
        let a = [(1u64, 3), (2, 1), (5, 2)];
        let b = [(1u64, 1), (3, 4), (5, 2)];
        // min: 1 + 0 + 0 + 2 = 3; max: 3 + 1 + 4 + 2 = 10
        assert_eq!(count_minmax_tanimoto(&a, &b), 0.3);
        // dot = 7, |a|² = 14, |b|² = 21
        assert_eq!(count_dot_tanimoto(&a, &b), 0.25);
    }

    #[test]
    fn empty_and_disjoint() {
        let empty: [(u64, u32); 0] = [];
        let a = [(1u64, 2)];
        let b = [(2u64, 2)];
        assert_eq!(count_minmax_tanimoto(&empty, &empty), 1.0);
        assert_eq!(count_dot_tanimoto(&empty, &empty), 1.0);
        assert_eq!(count_minmax_tanimoto(&empty, &a), 0.0);
        assert_eq!(count_dot_tanimoto(&a, &empty), 0.0);
        assert_eq!(count_minmax_tanimoto(&a, &b), 0.0);
    }

    #[test]
    fn large_counts_do_not_overflow() {
        let a = [(1u32, u32::MAX), (2, u32::MAX)];
        assert_eq!(count_minmax_tanimoto(&a, &a), 1.0);
        assert_eq!(count_dot_tanimoto(&a, &a), 1.0);
    }

    #[test]
    fn morgan_counts_are_self_similar_and_symmetric() {
        let counts = |smiles: &str| {
            let mol = chematic_smiles::parse(smiles).unwrap();
            sorted_counts(&crate::morgan_fp_counts(&mol, 2))
        };
        let hexane = counts("CCCCCC");
        let octane = counts("CCCCCCCC");
        assert_eq!(count_minmax_tanimoto(&hexane, &hexane), 1.0);
        let score = count_minmax_tanimoto(&hexane, &octane);
        assert!(score > 0.0 && score < 1.0);
        assert_eq!(score, count_minmax_tanimoto(&octane, &hexane));
    }
}
