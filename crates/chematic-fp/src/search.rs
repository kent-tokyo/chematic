//! Similarity-based nearest-neighbour search over a molecule database.
//!
//! [`nearest_neighbors`] computes fingerprints for every molecule in `db`,
//! measures Tanimoto similarity against a query fingerprint, and returns the
//! top-k results sorted by descending similarity.
//!
//! [`PreparedFingerprintIndex`] is the reusable path for repeated queries: it
//! computes the database fingerprints once and reuses them for every search.

mod dynamic;
pub use dynamic::{
    DynamicFingerprintIndex, DynamicIndexError, DynamicIndexMemoryStats, DynamicSearchStats,
};
#[cfg(feature = "snapshot")]
pub(crate) mod persistence;
#[cfg(feature = "snapshot")]
pub use persistence::{
    LegacySnapshotReceipt, SnapshotHeader, certify_legacy_snapshot_against,
    inspect_snapshot_header, migrate_legacy_snapshot, migrate_legacy_snapshot_against,
    verify_legacy_snapshot_against,
};

use chematic_core::Molecule;

use crate::bitvec::BitVec2048;
use crate::ecfp::{EcfpConfig, ecfp};
use crate::rdkit_morgan_ecfp4::{RdkitMorganError, rdkit_morgan_ecfp4_bitvec};

// ---------------------------------------------------------------------------
// Fingerprint type selector
// ---------------------------------------------------------------------------

/// Which fingerprint type to use for the similarity search.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FpType {
    /// ECFP4 (Morgan radius=2, 2048 bits). Default.
    #[default]
    Ecfp4,
    /// ECFP6 (Morgan radius=3, 2048 bits).
    Ecfp6,
    /// ECFP4 with chirality encoding enabled.
    Ecfp4Chiral,
    /// FCFP4 (feature-based circular FP).
    Fcfp4,
    /// MACCS 166-bit structural keys.
    Maccs,
    /// Topological path FP (max_len=7, 2048 bits).
    TopoPath,
    /// RDKit Morgan radius-2, 2048-bit compatible ECFP4. This profile is
    /// fallible because RDKit-parity aromaticity preprocessing can fail.
    RdkitEcfp4,
}

#[cfg(feature = "snapshot")]
impl FpType {
    /// The profile's name, as used by [`crate::versions`].
    pub(crate) fn name(self) -> &'static str {
        match self {
            FpType::Ecfp4 => "ecfp4",
            FpType::Ecfp6 => "ecfp6",
            FpType::Ecfp4Chiral => "ecfp4_chiral",
            FpType::Fcfp4 => "fcfp4",
            FpType::Maccs => "maccs",
            FpType::TopoPath => "topo_path",
            FpType::RdkitEcfp4 => "rdkit_ecfp4",
        }
    }
}

fn compute_fp(mol: &Molecule, fp_type: FpType) -> Result<BitVec2048, RdkitMorganError> {
    let fingerprint = match fp_type {
        FpType::Ecfp4 => ecfp(mol, &EcfpConfig::default()),
        FpType::Ecfp6 => ecfp(
            mol,
            &EcfpConfig {
                radius: 3,
                nbits: 2048,
                use_chirality: false,
                use_double_fold: false,
            },
        ),
        FpType::Ecfp4Chiral => ecfp(
            mol,
            &EcfpConfig {
                radius: 2,
                nbits: 2048,
                use_chirality: true,
                use_double_fold: false,
            },
        ),
        FpType::Fcfp4 => crate::fcfp::fcfp4(mol),
        FpType::Maccs => crate::maccs::maccs(mol),
        FpType::TopoPath => {
            crate::topo_path::topo_path(mol, &crate::topo_path::TopoPathConfig::default())
        }
        FpType::RdkitEcfp4 => return rdkit_morgan_ecfp4_bitvec(mol),
    };
    Ok(fingerprint)
}

/// One molecule's fingerprint for a [`PreparedFingerprintIndex`] profile,
/// computed without access to the index.
///
/// Values are independent of each other, so a large database can be
/// prepared on several threads and appended in input order with
/// [`PreparedFingerprintIndex::push_prepared`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PreparedFingerprint {
    fp_type: FpType,
    fingerprint: BitVec2048,
}

impl PreparedFingerprint {
    /// Compute the fingerprint `fp_type` selects for `mol`.
    pub fn try_new(mol: &Molecule, fp_type: FpType) -> Result<Self, RdkitMorganError> {
        Ok(Self {
            fp_type,
            fingerprint: compute_fp(mol, fp_type)?,
        })
    }

    /// Fingerprint family this value was computed for.
    pub fn fp_type(&self) -> FpType {
        self.fp_type
    }
}

/// A fingerprint preparation or query failure. The index never falls back to
/// a different fingerprint profile after this error.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum PreparedFingerprintError {
    Database {
        index: usize,
        source: RdkitMorganError,
    },
    Query {
        source: RdkitMorganError,
    },
}

impl std::fmt::Display for PreparedFingerprintError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Database { index, source } => {
                write!(
                    f,
                    "fingerprint preparation failed at database index {index}: {source}"
                )
            }
            Self::Query { source } => write!(f, "fingerprint query failed: {source}"),
        }
    }
}

impl std::error::Error for PreparedFingerprintError {}

/// A reusable, in-memory fingerprint index for repeated nearest-neighbour
/// queries over the same molecule database.
///
/// The index deliberately stores only fingerprints, not molecules. This keeps
/// the hot query path independent of parsing and molecular graph traversal.
/// Returned indices always refer to the order of the slice passed to [`new`].
#[derive(Debug, Clone)]
pub struct PreparedFingerprintIndex {
    fp_type: FpType,
    fingerprints: Vec<BitVec2048>,
    popcounts: Vec<u32>,
    popcount_buckets: Option<Vec<Vec<usize>>>,
}

const POPCOUNT_BUCKET_MIN_ENTRIES: usize = 4096;

fn build_popcount_buckets(popcounts: &[u32]) -> Option<Vec<Vec<usize>>> {
    if popcounts.len() < POPCOUNT_BUCKET_MIN_ENTRIES {
        return None;
    }
    let mut buckets = vec![Vec::new(); 2049];
    for (index, &count) in popcounts.iter().enumerate() {
        buckets[count as usize].push(index);
    }
    Some(buckets)
}

impl PreparedFingerprintIndex {
    /// Build an index by computing one fingerprint for each database molecule.
    pub fn new(db: &[Molecule], fp_type: FpType) -> Self {
        Self::try_new(db, fp_type).expect("non-fallible fingerprint profile failed")
    }

    /// Build an index with explicit failure reporting for fallible profiles.
    pub fn try_new(db: &[Molecule], fp_type: FpType) -> Result<Self, PreparedFingerprintError> {
        let mut index = Self {
            fp_type,
            fingerprints: Vec::with_capacity(db.len()),
            popcounts: Vec::with_capacity(db.len()),
            popcount_buckets: None,
        };
        for mol in db {
            index.try_push(mol)?;
        }
        Ok(index)
    }

    /// Append a molecule's fingerprint without retaining the molecule.
    ///
    /// On failure the index is unchanged. The error reports the next index
    /// position, so callers may skip a rejected molecule and continue.
    pub fn try_push(&mut self, mol: &Molecule) -> Result<(), PreparedFingerprintError> {
        let fingerprint =
            compute_fp(mol, self.fp_type).map_err(|source| PreparedFingerprintError::Database {
                index: self.len(),
                source,
            })?;
        self.push_fingerprint(fingerprint);
        Ok(())
    }

    /// Reserve room for at least `additional` more entries.
    ///
    /// Callers that know the database size up front avoid the repeated
    /// growth of the 256-byte-per-entry fingerprint storage, whose final
    /// reallocation otherwise briefly holds two copies of the index.
    pub fn reserve(&mut self, additional: usize) {
        self.fingerprints.reserve(additional);
        self.popcounts.reserve(additional);
    }

    /// Append a fingerprint computed by [`PreparedFingerprint::try_new`].
    ///
    /// The result is the same as [`try_push`](Self::try_push) on the
    /// molecule the fingerprint was computed from. Computing fingerprints
    /// separately lets callers prepare many molecules in parallel and then
    /// append them in input order.
    ///
    /// # Panics
    ///
    /// Panics if the fingerprint was computed for a different [`FpType`]
    /// than this index uses.
    pub fn push_prepared(&mut self, prepared: PreparedFingerprint) {
        assert_eq!(
            prepared.fp_type, self.fp_type,
            "prepared fingerprint profile differs from the index profile"
        );
        self.push_fingerprint(prepared.fingerprint);
    }

    fn push_fingerprint(&mut self, fingerprint: BitVec2048) {
        let popcount = fingerprint.popcount();
        let entry = self.len();
        self.popcounts.push(popcount);
        self.fingerprints.push(fingerprint);
        if let Some(buckets) = &mut self.popcount_buckets {
            buckets[popcount as usize].push(entry);
        } else if self.len() == POPCOUNT_BUCKET_MIN_ENTRIES {
            self.popcount_buckets = build_popcount_buckets(&self.popcounts);
        }
    }

    /// Fingerprint family used by this index.
    pub fn fp_type(&self) -> FpType {
        self.fp_type
    }

    /// Number of indexed molecules.
    pub fn len(&self) -> usize {
        self.fingerprints.len()
    }

    /// Whether the index contains no molecules.
    pub fn is_empty(&self) -> bool {
        self.fingerprints.is_empty()
    }

    /// Discard entries at and after `len`. Retained entries keep their IDs.
    /// The index's fingerprint profile is unchanged. Lengths greater than the
    /// current length have no effect.
    pub fn truncate(&mut self, len: usize) {
        if len >= self.len() {
            return;
        }
        self.fingerprints.truncate(len);
        self.popcounts.truncate(len);
        if len < POPCOUNT_BUCKET_MIN_ENTRIES {
            self.popcount_buckets = None;
        } else if let Some(buckets) = &mut self.popcount_buckets {
            for bucket in buckets {
                bucket.retain(|&index| index < len);
            }
        }
    }

    /// Remove all fingerprints while retaining the selected profile.
    pub fn clear(&mut self) {
        self.truncate(0);
    }

    /// Remove one entry in insertion order. Returns `false` if it does not
    /// exist. IDs greater than `index` decrease by one, so callers must update
    /// their external ID mapping. This operation takes linear time.
    pub fn remove(&mut self, index: usize) -> bool {
        if index >= self.len() {
            return false;
        }
        self.fingerprints.remove(index);
        self.popcounts.remove(index);
        if self.len() < POPCOUNT_BUCKET_MIN_ENTRIES {
            self.popcount_buckets = None;
        } else if let Some(buckets) = &mut self.popcount_buckets {
            for bucket in buckets {
                bucket.retain(|&entry| entry != index);
                for entry in bucket {
                    if *entry > index {
                        *entry -= 1;
                    }
                }
            }
        }
        true
    }

    /// Count fingerprints whose bit populations can reach an inclusive
    /// Tanimoto threshold. This is a candidate upper bound, not a hit count.
    /// Invalid thresholds return `None`.
    pub fn population_screen_count(&self, query_fp: &BitVec2048, threshold: f64) -> Option<usize> {
        if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            return None;
        }
        let (lo, hi) = population_bounds(query_fp.popcount(), threshold);
        Some(match &self.popcount_buckets {
            Some(buckets) => buckets[lo as usize..=hi as usize]
                .iter()
                .map(Vec::len)
                .sum(),
            None => self
                .popcounts
                .iter()
                .filter(|&&count| (lo..=hi).contains(&count))
                .count(),
        })
    }

    /// Compute the query fingerprint and count population-screen candidates.
    /// Invalid thresholds return `Ok(None)` without computing a fingerprint.
    pub fn try_population_screen_count(
        &self,
        query: &Molecule,
        threshold: f64,
    ) -> Result<Option<usize>, PreparedFingerprintError> {
        if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            return Ok(None);
        }
        let fp = compute_fp(query, self.fp_type)
            .map_err(|source| PreparedFingerprintError::Query { source })?;
        Ok(self.population_screen_count(&fp, threshold))
    }

    /// Consume this index and group fingerprints by their bit population.
    ///
    /// The resulting immutable index retains insertion-order result IDs. It
    /// can skip contiguous groups for selective thresholds, at the cost of
    /// a one-time reordering and additional temporary index storage.
    pub fn into_population_sorted(self) -> PopulationSortedFingerprintIndex {
        let Self {
            fp_type,
            mut fingerprints,
            popcounts,
            popcount_buckets,
        } = self;
        // The sorted index does not use the buckets; free them before
        // allocating the permutation arrays.
        drop(popcount_buckets);
        let n = fingerprints.len();
        // Sorted positions are stored as u32: 2^32 fingerprints would already
        // need a terabyte of memory.
        let n32 = u32::try_from(n).expect("index exceeds u32 positions");
        let mut offsets = vec![0usize; 2050];
        for &count in &popcounts {
            offsets[count as usize + 1] += 1;
        }
        for population in 1..offsets.len() {
            offsets[population] += offsets[population - 1];
        }
        // A stable counting sort keeps insertion order inside each group.
        let mut next = offsets.clone();
        let mut original_indices = vec![0u32; n];
        let mut destinations = vec![0u32; n];
        for (original, &count) in (0..n32).zip(&popcounts) {
            let position = &mut next[count as usize];
            original_indices[*position] = original;
            destinations[original as usize] = *position as u32;
            *position += 1;
        }
        drop(popcounts);
        // destinations follows each fingerprint as it moves; each swap puts
        // at least one fingerprint in its final position without a second
        // copy of the 256-byte fingerprint array.
        for i in 0..n {
            while destinations[i] as usize != i {
                let target = destinations[i] as usize;
                fingerprints.swap(i, target);
                destinations.swap(i, target);
            }
        }
        drop(destinations);
        let parity_folds = if n >= 4096 {
            fingerprints
                .iter()
                .map(BitVec2048::parity_fold_128)
                .collect()
        } else {
            Vec::new()
        };
        PopulationSortedFingerprintIndex {
            fp_type,
            fingerprints,
            parity_folds,
            original_indices,
            offsets,
        }
    }

    /// Search the prepared database with a molecule query.
    pub fn search(&self, query: &Molecule, k: usize) -> Vec<(usize, f64)> {
        let query_fp =
            compute_fp(query, self.fp_type).expect("non-fallible fingerprint profile failed");
        self.search_fp(&query_fp, k)
    }

    /// Search using a fallible fingerprint profile without fallback.
    pub fn try_search(
        &self,
        query: &Molecule,
        k: usize,
    ) -> Result<Vec<(usize, f64)>, PreparedFingerprintError> {
        let query_fp = compute_fp(query, self.fp_type)
            .map_err(|source| PreparedFingerprintError::Query { source })?;
        Ok(self.search_fp(&query_fp, k))
    }

    /// Search the prepared database with an already computed fingerprint.
    pub fn search_fp(&self, query_fp: &BitVec2048, k: usize) -> Vec<(usize, f64)> {
        nearest_neighbors_from_prepared_fp(query_fp, &self.fingerprints, &self.popcounts, k)
    }

    /// Search with an inclusive Tanimoto threshold.
    ///
    /// A threshold of `0.0` includes zero-score candidates. Results are
    /// ordered by descending score and then database index, matching the
    /// top-k search contract.
    pub fn search_fp_threshold(
        &self,
        query_fp: &BitVec2048,
        threshold: f64,
        k: usize,
    ) -> Vec<(usize, f64)> {
        if k > 0
            && threshold > 0.0
            && threshold < 1.0
            && let Some(buckets) = &self.popcount_buckets
        {
            let query_count = query_fp.popcount();
            // An upper bound for the Tanimoto of two populations is
            // min(q, p) / max(q, p). Division uses the same f64 rounding
            // as the score, preserving inclusive cutoff boundaries.
            let (mut lo, mut hi) = (0u32, 2048u32);
            if query_count == 0 {
                hi = 0;
            } else {
                while lo < query_count && f64::from(lo) / f64::from(query_count) < threshold {
                    lo += 1;
                }
                while hi > query_count && f64::from(query_count) / f64::from(hi) < threshold {
                    hi -= 1;
                }
            }
            let eligible = &buckets[lo as usize..=hi as usize];
            let count: usize = eligible.iter().map(Vec::len).sum();
            // Random fingerprint reads can cost more than a sequential scan;
            // use the buckets only when the population bound is selective.
            if count <= self.len() / 16 {
                let mut scores = Vec::new();
                for bucket in eligible {
                    for &i in bucket {
                        let score = query_fp.tanimoto_with_counts_f64(
                            &self.fingerprints[i],
                            query_count,
                            self.popcounts[i],
                        );
                        if score >= threshold {
                            scores.push((i, score));
                        }
                    }
                }
                rank_top_k(&mut scores, k);
                return scores;
            }
        }
        nearest_neighbors_from_prepared_fp_threshold(
            query_fp,
            &self.fingerprints,
            &self.popcounts,
            threshold,
            k,
        )
    }

    /// Search the prepared database with an inclusive Tanimoto threshold.
    pub fn search_threshold(
        &self,
        query: &Molecule,
        threshold: f64,
        k: usize,
    ) -> Vec<(usize, f64)> {
        let query_fp =
            compute_fp(query, self.fp_type).expect("non-fallible fingerprint profile failed");
        self.search_fp_threshold(&query_fp, threshold, k)
    }

    /// Fallible threshold search without switching fingerprint profiles.
    pub fn try_search_threshold(
        &self,
        query: &Molecule,
        threshold: f64,
        k: usize,
    ) -> Result<Vec<(usize, f64)>, PreparedFingerprintError> {
        let query_fp = compute_fp(query, self.fp_type)
            .map_err(|source| PreparedFingerprintError::Query { source })?;
        Ok(self.search_fp_threshold(&query_fp, threshold, k))
    }
}

/// An immutable prepared fingerprint index grouped by bit population.
///
/// Construct it with [`PreparedFingerprintIndex::into_population_sorted`].
/// Search result IDs remain the insertion-order IDs of the original index.
#[derive(Debug, Clone)]
pub struct PopulationSortedFingerprintIndex {
    fp_type: FpType,
    fingerprints: Vec<BitVec2048>,
    // Separate from the full fingerprints so rejecting a candidate only
    // reads the compact array. Positions follow the same population order.
    parity_folds: Vec<[u64; 2]>,
    original_indices: Vec<u32>,
    offsets: Vec<usize>,
}

impl PopulationSortedFingerprintIndex {
    /// Fingerprint family used by this index.
    pub fn fp_type(&self) -> FpType {
        self.fp_type
    }

    /// Number of indexed fingerprints.
    pub fn len(&self) -> usize {
        self.fingerprints.len()
    }

    /// Whether the index is empty.
    pub fn is_empty(&self) -> bool {
        self.fingerprints.is_empty()
    }

    /// Restore insertion order without recomputing fingerprints.
    ///
    /// This consumes the sorted index and reorders its existing allocation
    /// in place. Search IDs remain the original insertion-order positions.
    pub fn into_prepared(self) -> PreparedFingerprintIndex {
        let Self {
            fp_type,
            mut fingerprints,
            mut original_indices,
            ..
        } = self;
        for i in 0..fingerprints.len() {
            while original_indices[i] as usize != i {
                let target = original_indices[i] as usize;
                fingerprints.swap(i, target);
                original_indices.swap(i, target);
            }
        }
        let popcounts: Vec<_> = fingerprints.iter().map(BitVec2048::popcount).collect();
        let popcount_buckets = build_popcount_buckets(&popcounts);
        PreparedFingerprintIndex {
            fp_type,
            fingerprints,
            popcounts,
            popcount_buckets,
        }
    }

    /// Number of fingerprints whose bit populations can reach `threshold`.
    ///
    /// This is an upper bound on candidates after the population screen, not
    /// a count of hits or measured memory reads. Returns `None` for a non-finite
    /// threshold or a threshold outside the inclusive interval [0, 1].
    pub fn population_screen_count(&self, query_fp: &BitVec2048, threshold: f64) -> Option<usize> {
        if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            return None;
        }
        let (lo, hi) = population_bounds(query_fp.popcount(), threshold);
        Some(self.offsets[hi as usize + 1] - self.offsets[lo as usize])
    }

    /// Population-screen upper bound for a molecule query with explicit
    /// fingerprint errors. Invalid thresholds return `Ok(None)`.
    pub fn try_population_screen_count(
        &self,
        query: &Molecule,
        threshold: f64,
    ) -> Result<Option<usize>, PreparedFingerprintError> {
        if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            return Ok(None);
        }
        let fp = compute_fp(query, self.fp_type)
            .map_err(|source| PreparedFingerprintError::Query { source })?;
        Ok(self.population_screen_count(&fp, threshold))
    }

    /// Search with a fallible fingerprint profile.
    pub fn try_search(
        &self,
        query: &Molecule,
        k: usize,
    ) -> Result<Vec<(usize, f64)>, PreparedFingerprintError> {
        self.try_search_threshold(query, 0.0, k)
    }

    /// Search with an inclusive threshold and explicit query errors.
    pub fn try_search_threshold(
        &self,
        query: &Molecule,
        threshold: f64,
        k: usize,
    ) -> Result<Vec<(usize, f64)>, PreparedFingerprintError> {
        let query_fp = compute_fp(query, self.fp_type)
            .map_err(|source| PreparedFingerprintError::Query { source })?;
        Ok(self.search_fp_threshold(&query_fp, threshold, k))
    }

    /// Search with an already computed fingerprint and inclusive threshold.
    pub fn search_fp_threshold(
        &self,
        query_fp: &BitVec2048,
        threshold: f64,
        k: usize,
    ) -> Vec<(usize, f64)> {
        if k == 0 || self.is_empty() || !threshold.is_finite() || !(0.0..=1.0).contains(&threshold)
        {
            return Vec::new();
        }
        let query_count = query_fp.popcount();
        if threshold == 1.0 {
            return self.exact_fingerprint_hits(query_fp, query_count, k);
        }
        let (lo, hi) = population_bounds(query_count, threshold);
        let eligible = self.offsets[hi as usize + 1] - self.offsets[lo as usize];
        let use_heap = k <= 16 && eligible >= 4096;
        let (adaptive_heap, exact_top_one) =
            self.adaptive_search_strategy(query_fp, query_count, threshold, use_heap, k);
        if let Some(hit) = exact_top_one {
            return vec![hit];
        }
        let mut heap: std::collections::BinaryHeap<HeapHit> =
            std::collections::BinaryHeap::with_capacity(if use_heap { k } else { 0 });
        let mut scores = Vec::new();
        // For small top-k queries the current worst retained score can become
        // much stricter than a low requested threshold. The parity bound can
        // then eliminate candidates without reading their full fingerprints.
        let query_fold = ((threshold >= 0.7 || adaptive_heap) && !self.parity_folds.is_empty())
            .then(|| query_fp.parity_fold_128());
        macro_rules! score_candidate {
            ($index:expr, $population:expr, $minimum:expr) => {{
                let intersection = query_fp.intersection_popcount(&self.fingerprints[$index]);
                if intersection >= $minimum {
                    let score = popcount_tanimoto(intersection, query_count, $population);
                    if score >= threshold {
                        let hit = (self.original_indices[$index] as usize, score);
                        if use_heap {
                            retain_top_hit(&mut heap, k, HeapHit(hit));
                        } else {
                            scores.push(hit);
                        }
                    }
                }
            }};
        }
        for population in lo..=hi {
            // Compute the smallest passing intersection once per population,
            // using the same floating-point score as the final result.
            if self.offsets[population as usize] == self.offsets[population as usize + 1] {
                continue;
            }
            let mut min_intersection = min_passing_intersection(query_count, population, threshold);
            if min_intersection > query_count.min(population) {
                continue;
            }
            // |query XOR candidate| is the sum of their populations minus
            // twice their intersection. Use the same inclusive cutoff here.
            let mut max_distance = query_count + population - 2 * min_intersection;
            let range = self.offsets[population as usize]..self.offsets[population as usize + 1];
            if !adaptive_heap {
                // The cutoff is fixed for this bucket. Keep the parity choice
                // outside the hot loop for high-threshold and all-hit queries.
                let population_fold = query_fold.filter(|_| max_distance < 128);
                for i in range {
                    if self.fold_distance_exceeds(population_fold, i, max_distance) {
                        continue;
                    }
                    score_candidate!(i, population, min_intersection);
                }
                continue;
            }
            for i in range {
                // Refresh periodically rather than for each fingerprint. A
                // stale bound is only weaker and never drops a valid result.
                // Keep the cutoff inclusive so tied scores can replace a hit
                // with a larger original ID.
                if i % 64 == 0 && heap.len() == k {
                    let cutoff = threshold.max(heap.peek().expect("full heap").0.1);
                    min_intersection = min_passing_intersection(query_count, population, cutoff);
                    if min_intersection > query_count.min(population) {
                        break;
                    }
                    max_distance = query_count + population - 2 * min_intersection;
                }
                let population_fold = query_fold.filter(|_| max_distance < 128);
                if self.fold_distance_exceeds(population_fold, i, max_distance) {
                    continue;
                }
                score_candidate!(i, population, min_intersection);
            }
        }
        scores.extend(heap.into_iter().map(|hit| hit.0));
        rank_top_k(&mut scores, k);
        scores
    }

    /// At low thresholds, avoid fold screening for queries without an exact
    /// match. A top-1 exact hit can be returned directly; other exact hits
    /// benefit from the adaptive cutoff when encountered.
    #[inline]
    fn adaptive_search_strategy(
        &self,
        query_fp: &BitVec2048,
        query_count: u32,
        threshold: f64,
        use_heap: bool,
        k: usize,
    ) -> (bool, Option<(usize, f64)>) {
        if !use_heap || threshold >= 0.7 {
            return (false, None);
        }
        if threshold >= 0.4 {
            return (true, None);
        }
        let exact = self.exact_fingerprint_hits(query_fp, query_count, 1);
        if k == 1 && !exact.is_empty() {
            return (false, exact.first().copied());
        }
        (!exact.is_empty(), None)
    }

    #[inline]
    fn fold_distance_exceeds(
        &self,
        query_fold: Option<[u64; 2]>,
        index: usize,
        max_distance: u32,
    ) -> bool {
        query_fold.is_some_and(|[qa, qb]| {
            let [ca, cb] = self.parity_folds[index];
            (qa ^ ca).count_ones() + (qb ^ cb).count_ones() > max_distance
        })
    }

    fn exact_fingerprint_hits(
        &self,
        query_fp: &BitVec2048,
        query_count: u32,
        k: usize,
    ) -> Vec<(usize, f64)> {
        // Each population bucket is built in insertion order, and the
        // stable grouping preserves it. All exact scores tie, so the
        // first k equal fingerprints are already the final ranking.
        let start = self.offsets[query_count as usize];
        let end = self.offsets[query_count as usize + 1];
        let query_fold = (!self.parity_folds.is_empty()).then(|| query_fp.parity_fold_128());
        (start..end)
            .filter(|&i| query_fold.is_none_or(|fold| self.parity_folds[i] == fold))
            .filter(|&i| self.fingerprints[i] == *query_fp)
            .take(k)
            .map(|i| (self.original_indices[i] as usize, 1.0))
            .collect()
    }
}

/// Tanimoto score from an intersection and the two populations.
fn popcount_tanimoto(intersection: u32, query_count: u32, population: u32) -> f64 {
    let union = query_count + population - intersection;
    if union == 0 {
        1.0
    } else {
        f64::from(intersection) / f64::from(union)
    }
}

/// Inclusive population range that can reach `threshold` for a query with
/// `query_count` bits. min(q, p) / max(q, p) is an inclusive upper bound on
/// Tanimoto for populations q and p; the f64 division preserves the same
/// cutoff rounding as the score calculation.
fn population_bounds(query_count: u32, threshold: f64) -> (u32, u32) {
    let (mut lo, mut hi) = (0u32, 2048u32);
    if threshold > 0.0 {
        if query_count == 0 {
            hi = 0;
        } else {
            while lo < query_count && f64::from(lo) / f64::from(query_count) < threshold {
                lo += 1;
            }
            while hi > query_count && f64::from(query_count) / f64::from(hi) < threshold {
                hi -= 1;
            }
        }
    }
    (lo, hi)
}

/// Smallest intersection whose score passes `threshold`, computed with the
/// same floating-point score as the final result.
fn min_passing_intersection(query_count: u32, population: u32, threshold: f64) -> u32 {
    let mut min_intersection = 0u32;
    let mut max_intersection = if threshold > 0.0 {
        query_count.min(population)
    } else {
        0
    };
    while min_intersection < max_intersection {
        let mid = (min_intersection + max_intersection) / 2;
        if popcount_tanimoto(mid, query_count, population) < threshold {
            min_intersection = mid + 1;
        } else {
            max_intersection = mid;
        }
    }
    min_intersection
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Return the `k` most similar molecules in `db` to `query`, sorted by
/// descending Tanimoto similarity.
///
/// Returns `Vec<(db_index, tanimoto)>` where `db_index` is the 0-based
/// position in `db`.  If `db` has fewer than `k` molecules, all are returned.
/// Zero-score molecules remain eligible so the result contains
/// `min(k, db.len())` entries, even when the query shares no fingerprint bits
/// with some or all database molecules.
pub fn nearest_neighbors(
    query: &Molecule,
    db: &[Molecule],
    k: usize,
    fp_type: FpType,
) -> Vec<(usize, f64)> {
    if k == 0 || db.is_empty() {
        return vec![];
    }

    PreparedFingerprintIndex::new(db, fp_type).search(query, k)
}

/// Fallible nearest-neighbour search for profiles such as RDKit-compatible
/// ECFP4. No alternate fingerprint profile is used after a failure.
pub fn try_nearest_neighbors(
    query: &Molecule,
    db: &[Molecule],
    k: usize,
    fp_type: FpType,
) -> Result<Vec<(usize, f64)>, PreparedFingerprintError> {
    if k == 0 || db.is_empty() {
        return Ok(vec![]);
    }
    PreparedFingerprintIndex::try_new(db, fp_type)?.try_search(query, k)
}

/// Like [`nearest_neighbors`] but accepts a pre-computed query fingerprint.
///
/// Use this when you need to search multiple query fingerprints against the
/// same database to avoid recomputing database fingerprints each time.
pub fn nearest_neighbors_from_fp(
    query_fp: &BitVec2048,
    db_fps: &[BitVec2048],
    k: usize,
) -> Vec<(usize, f64)> {
    if k == 0 || db_fps.is_empty() {
        return vec![];
    }

    let query_popcount = query_fp.popcount();
    let mut scores: Vec<(usize, f64)> = db_fps
        .iter()
        .enumerate()
        .map(|(i, fp)| {
            (
                i,
                query_fp.tanimoto_with_counts_f64(fp, query_popcount, fp.popcount()),
            )
        })
        .collect();

    rank_top_k(&mut scores, k);
    scores
}

fn nearest_neighbors_from_prepared_fp(
    query_fp: &BitVec2048,
    db_fps: &[BitVec2048],
    db_popcounts: &[u32],
    k: usize,
) -> Vec<(usize, f64)> {
    if k == 0 || db_fps.is_empty() {
        return vec![];
    }

    if k <= 16 && db_fps.len() >= 4096 {
        return small_top_k(query_fp, db_fps, db_popcounts, k);
    }
    let query_popcount = query_fp.popcount();
    let mut scores: Vec<(usize, f64)> = db_fps
        .iter()
        .zip(db_popcounts.iter().copied())
        .enumerate()
        .map(|(i, (fp, popcount))| {
            (
                i,
                query_fp.tanimoto_with_counts_f64(fp, query_popcount, popcount),
            )
        })
        .collect();
    rank_top_k(&mut scores, k);
    scores
}

fn nearest_neighbors_from_prepared_fp_threshold(
    query_fp: &BitVec2048,
    db_fps: &[BitVec2048],
    db_popcounts: &[u32],
    threshold: f64,
    k: usize,
) -> Vec<(usize, f64)> {
    if k == 0 || db_fps.is_empty() || !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
        return vec![];
    }

    if threshold == 0.0 && k <= 16 && db_fps.len() >= 4096 {
        return small_top_k(query_fp, db_fps, db_popcounts, k);
    }
    let query_popcount = query_fp.popcount();
    // A Tanimoto score of 1 requires equal populations; discard other
    // candidates before reading their fingerprint words.
    let mut scores: Vec<(usize, f64)> = if threshold == 1.0 {
        db_fps
            .iter()
            .zip(db_popcounts.iter().copied())
            .enumerate()
            .filter_map(|(i, (fp, popcount))| {
                if popcount != query_popcount {
                    return None;
                }
                let score = query_fp.tanimoto_with_counts_f64(fp, query_popcount, popcount);
                (score >= threshold).then_some((i, score))
            })
            .collect()
    } else {
        db_fps
            .iter()
            .zip(db_popcounts.iter().copied())
            .enumerate()
            .map(|(i, (fp, popcount))| {
                (
                    i,
                    query_fp.tanimoto_with_counts_f64(fp, query_popcount, popcount),
                )
            })
            .filter(|(_, score)| *score >= threshold)
            .collect()
    };
    rank_top_k(&mut scores, k);
    scores
}

// BinaryHeap keeps the worst currently retained hit at its root. All scores
// are finite Tanimoto values, so the public ranking is a total order here.
#[derive(Debug, PartialEq)]
struct HeapHit((usize, f64));
impl Eq for HeapHit {}
impl Ord for HeapHit {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        compare_rank(&self.0, &other.0)
    }
}
impl PartialOrd for HeapHit {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

fn small_top_k(
    query_fp: &BitVec2048,
    db_fps: &[BitVec2048],
    db_popcounts: &[u32],
    k: usize,
) -> Vec<(usize, f64)> {
    let mut best = std::collections::BinaryHeap::with_capacity(k);
    let query_popcount = query_fp.popcount();
    for (i, (fp, popcount)) in db_fps.iter().zip(db_popcounts.iter().copied()).enumerate() {
        let hit = HeapHit((
            i,
            query_fp.tanimoto_with_counts_f64(fp, query_popcount, popcount),
        ));
        if best.len() < k {
            best.push(hit);
        } else if hit < *best.peek().expect("nonzero k") {
            *best.peek_mut().expect("nonzero k") = hit;
        }
    }
    let mut scores: Vec<_> = best.into_iter().map(|hit| hit.0).collect();
    scores.sort_unstable_by(compare_rank);
    scores
}

/// Keep the exact top-k set while avoiding a full sort of the candidate list.
/// Both selection and final ordering use the public deterministic contract:
/// similarity descending, then database index ascending.
#[inline]
fn retain_top_hit(heap: &mut std::collections::BinaryHeap<HeapHit>, k: usize, hit: HeapHit) {
    if heap.len() < k {
        heap.push(hit);
    } else if hit < *heap.peek().expect("nonzero k") {
        *heap.peek_mut().expect("nonzero k") = hit;
    }
}

fn rank_top_k(scores: &mut Vec<(usize, f64)>, k: usize) {
    if scores.len() > k {
        scores.select_nth_unstable_by(k - 1, compare_rank);
        scores.truncate(k);
    }
    scores.sort_unstable_by(compare_rank);
}

fn compare_rank(a: &(usize, f64), b: &(usize, f64)) -> std::cmp::Ordering {
    b.1.partial_cmp(&a.1)
        .unwrap_or(std::cmp::Ordering::Equal)
        .then_with(|| a.0.cmp(&b.0))
}

#[cfg(test)]
mod tests;
