//! Incremental in-memory indexes with stable insertion IDs and tombstones.
//!
//! Updates are made in memory; snapshots persist the current state but do not
//! journal changes. Search uses population bounds and retains at most k hits.
#[cfg(feature = "snapshot")]
#[path = "dynamic_delta.rs"]
mod delta;
#[cfg(feature = "snapshot")]
#[path = "dynamic_persistence.rs"]
mod persistence;

use super::{
    BitVec2048, FpType, HeapHit, Molecule, PreparedFingerprintError, PreparedFingerprintIndex,
    build_popcount_buckets, compare_rank, population_bounds,
};

#[derive(Debug)]
#[non_exhaustive]
pub enum DynamicIndexError {
    IdExhausted,
    Fingerprint(PreparedFingerprintError),
}
impl std::fmt::Display for DynamicIndexError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::IdExhausted => write!(f, "stable ID space exhausted"),
            Self::Fingerprint(e) => write!(f, "{e}"),
        }
    }
}
impl std::error::Error for DynamicIndexError {}

/// Exact in-memory search with stable IDs, append, logical deletion and compaction.
/// IDs are not reused. Snapshots persist state, not individual updates.
#[derive(Debug, Clone)]
pub struct DynamicFingerprintIndex {
    index: PreparedFingerprintIndex,
    ids: Vec<usize>,
    live: Vec<bool>,
    next_id: usize,
    active: usize,
    #[cfg(feature = "snapshot")]
    snapshot_digest: std::sync::OnceLock<[u8; 32]>,
}

/// Work performed by one dynamic-index query. Tombstones are never scored.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct DynamicSearchStats {
    /// Index slots examined, including tombstones.
    pub slots_examined: usize,
    /// Live entries remaining after the population bound.
    pub population_candidates: usize,
    /// Fingerprints compared exactly against the query.
    pub exact_comparisons: usize,
    /// Candidates meeting the threshold, before the top-k limit.
    pub matching_candidates: usize,
    /// Whether selective population buckets avoided scanning every slot.
    pub used_population_buckets: bool,
}

/// Approximate retained heap capacity, excluding allocator overhead and query temporaries.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct DynamicIndexMemoryStats {
    pub fingerprint_bytes: usize,
    pub popcount_bytes: usize,
    pub stable_id_bytes: usize,
    pub live_flags_bytes: usize,
    /// Bucket vector headers plus their retained index capacities.
    pub population_bucket_bytes: usize,
}

impl DynamicIndexMemoryStats {
    /// Sum of the estimated heap capacities, not process RSS.
    pub fn total_bytes(&self) -> usize {
        self.fingerprint_bytes
            + self.popcount_bytes
            + self.stable_id_bytes
            + self.live_flags_bytes
            + self.population_bucket_bytes
    }
}
impl DynamicFingerprintIndex {
    pub fn new(profile: FpType) -> Self {
        Self {
            index: PreparedFingerprintIndex::new(&[], profile),
            ids: Vec::new(),
            live: Vec::new(),
            next_id: 0,
            active: 0,
            #[cfg(feature = "snapshot")]
            snapshot_digest: std::sync::OnceLock::new(),
        }
    }
    pub fn len(&self) -> usize {
        self.active
    }
    pub fn is_empty(&self) -> bool {
        self.active == 0
    }
    pub fn allocated_len(&self) -> usize {
        self.ids.len()
    }
    pub fn profile(&self) -> FpType {
        self.index.fp_type()
    }
    /// Estimate retained heap capacity; excludes allocator overhead, stack and query heaps.
    pub fn memory_stats(&self) -> DynamicIndexMemoryStats {
        let buckets = self.index.popcount_buckets.as_ref();
        DynamicIndexMemoryStats {
            fingerprint_bytes: self.index.fingerprints.capacity()
                * std::mem::size_of::<BitVec2048>(),
            popcount_bytes: self.index.popcounts.capacity() * std::mem::size_of::<u32>(),
            stable_id_bytes: self.ids.capacity() * std::mem::size_of::<usize>(),
            live_flags_bytes: self.live.capacity() * std::mem::size_of::<bool>(),
            population_bucket_bytes: buckets.map_or(0, |b| {
                b.capacity() * std::mem::size_of::<Vec<usize>>()
                    + b.iter()
                        .map(|bucket| bucket.capacity() * std::mem::size_of::<usize>())
                        .sum::<usize>()
            }),
        }
    }
    /// Forget the cached digest after a change that alters the snapshot bytes.
    fn invalidate_snapshot_digest(&mut self) {
        #[cfg(feature = "snapshot")]
        self.snapshot_digest.take();
    }
    /// Add a molecule and return its never-reused stable ID.
    pub fn try_push(&mut self, mol: &Molecule) -> Result<usize, DynamicIndexError> {
        let next = self
            .next_id
            .checked_add(1)
            .ok_or(DynamicIndexError::IdExhausted)?;
        self.invalidate_snapshot_digest();
        self.index
            .try_push(mol)
            .map_err(DynamicIndexError::Fingerprint)?;
        let id = self.next_id;
        self.ids.push(id);
        self.live.push(true);
        self.next_id = next;
        self.active += 1;
        Ok(id)
    }
    /// Mark an existing live ID deleted. Returns false for missing or deleted IDs.
    pub fn remove(&mut self, id: usize) -> bool {
        let Ok(i) = self.ids.binary_search(&id) else {
            return false;
        };
        if !self.live[i] {
            return false;
        }
        self.invalidate_snapshot_digest();
        self.live[i] = false;
        self.active -= 1;
        true
    }
    /// Drop tombstoned fingerprints, release excess vector capacity where
    /// possible, and rebuild the population screen.
    /// Live IDs and the next assigned ID remain unchanged.
    pub fn compact(&mut self) -> usize {
        let removed = self.ids.len() - self.active;
        if removed == 0 {
            return 0;
        }
        self.invalidate_snapshot_digest();
        let mut i = 0usize;
        self.index.fingerprints.retain(|_| {
            let keep = self.live[i];
            i += 1;
            keep
        });
        let mut i = 0usize;
        self.index.popcounts.retain(|_| {
            let keep = self.live[i];
            i += 1;
            keep
        });
        let mut i = 0usize;
        self.ids.retain(|_| {
            let keep = self.live[i];
            i += 1;
            keep
        });
        self.live.clear();
        self.live.resize(self.active, true);
        self.index.fingerprints.shrink_to_fit();
        self.index.popcounts.shrink_to_fit();
        self.ids.shrink_to_fit();
        self.live.shrink_to_fit();
        self.index.popcount_buckets = build_popcount_buckets(&self.index.popcounts);
        removed
    }
    /// Return exact hits sorted by descending score, then ascending stable ID.
    /// Invalid thresholds and zero k follow `PreparedFingerprintIndex` semantics.
    pub fn search_fp_threshold(
        &self,
        query: &BitVec2048,
        threshold: f64,
        k: usize,
    ) -> Vec<(usize, f64)> {
        self.search_fp_threshold_with_stats(query, threshold, k).0
    }

    /// Search and report the actual work performed. Invalid thresholds and
    /// zero `k` return no hits and zero counts, as in `search_fp_threshold`.
    pub fn search_fp_threshold_with_stats(
        &self,
        query: &BitVec2048,
        threshold: f64,
        k: usize,
    ) -> (Vec<(usize, f64)>, DynamicSearchStats) {
        let mut stats = DynamicSearchStats::default();
        if k == 0 || !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            return (Vec::new(), stats);
        }
        let query_count = query.popcount();
        let (lo, hi) = population_bounds(query_count, threshold);
        let mut best = std::collections::BinaryHeap::with_capacity(k.min(self.active));
        let mut examine = |i: usize| {
            stats.slots_examined += 1;
            let population = self.index.popcounts[i];
            if !self.live[i] || population < lo || population > hi {
                return;
            }
            stats.population_candidates += 1;
            stats.exact_comparisons += 1;
            let score = query.tanimoto_with_counts_f64(
                &self.index.fingerprints[i],
                query_count,
                population,
            );
            if score < threshold {
                return;
            }
            stats.matching_candidates += 1;
            let hit = HeapHit((self.ids[i], score));
            if best.len() < k {
                best.push(hit);
            } else if hit < *best.peek().expect("nonzero k") {
                *best.peek_mut().expect("nonzero k") = hit;
            }
        };
        let eligible = self
            .index
            .popcount_buckets
            .as_ref()
            .map(|b| &b[lo as usize..=hi as usize]);
        let selective =
            eligible.is_some_and(|b| b.iter().map(Vec::len).sum::<usize>() <= self.ids.len() / 16);
        if selective {
            for bucket in eligible.expect("selective buckets exist") {
                for &i in bucket {
                    examine(i);
                }
            }
        } else {
            for i in 0..self.ids.len() {
                examine(i);
            }
        }
        stats.used_population_buckets = selective;
        let mut hits: Vec<_> = best.into_iter().map(|hit| hit.0).collect();
        hits.sort_unstable_by(compare_rank);
        (hits, stats)
    }
}
