//! Incremental in-memory indexes with stable insertion IDs and tombstones.
//!
//! This is an in-memory update layer, not an on-disk journal. Searches ask the
//! underlying index for all threshold hits before filtering deleted entries,
//! so memory use and latency can grow with the number of matches.
use super::{
    BitVec2048, FpType, Molecule, PreparedFingerprintError, PreparedFingerprintIndex,
    build_popcount_buckets,
};

#[derive(Debug)]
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
/// IDs are not reused. This type does not persist updates across processes.
#[derive(Debug, Clone)]
pub struct DynamicFingerprintIndex {
    index: PreparedFingerprintIndex,
    ids: Vec<usize>,
    live: Vec<bool>,
    next_id: usize,
    active: usize,
}
impl DynamicFingerprintIndex {
    pub fn new(profile: FpType) -> Self {
        Self {
            index: PreparedFingerprintIndex::new(&[], profile),
            ids: Vec::new(),
            live: Vec::new(),
            next_id: 0,
            active: 0,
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
    /// Add a molecule and return its never-reused stable ID.
    pub fn try_push(&mut self, mol: &Molecule) -> Result<usize, DynamicIndexError> {
        let next = self
            .next_id
            .checked_add(1)
            .ok_or(DynamicIndexError::IdExhausted)?;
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
        self.live[i] = false;
        self.active -= 1;
        true
    }
    /// Drop tombstoned fingerprints and rebuild the population screen.
    /// Live IDs and the next assigned ID remain unchanged.
    pub fn compact(&mut self) -> usize {
        let removed = self.ids.len() - self.active;
        if removed == 0 {
            return 0;
        }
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
        if k == 0 {
            return Vec::new();
        }
        self.index
            .search_fp_threshold(query, threshold, self.index.len())
            .into_iter()
            .filter_map(|(i, score)| self.live[i].then_some((self.ids[i], score)))
            .take(k)
            .collect()
    }
}
