//! Similarity-based nearest-neighbour search over a molecule database.
//!
//! [`nearest_neighbors`] computes fingerprints for every molecule in `db`,
//! measures Tanimoto similarity against a query fingerprint, and returns the
//! top-k results sorted by descending similarity.
//!
//! [`PreparedFingerprintIndex`] is the reusable path for repeated queries: it
//! computes the database fingerprints once and reuses them for every search.

mod persistence;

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

/// A fingerprint preparation or query failure. The index never falls back to
/// a different fingerprint profile after this error.
#[derive(Debug, Clone, PartialEq, Eq)]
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
        let popcount = fingerprint.popcount();
        let entry = self.len();
        self.popcounts.push(popcount);
        self.fingerprints.push(fingerprint);
        if let Some(buckets) = &mut self.popcount_buckets {
            buckets[popcount as usize].push(entry);
        } else if self.len() == 4096 {
            let mut buckets = vec![Vec::new(); 2049];
            for (i, &count) in self.popcounts.iter().enumerate() {
                buckets[count as usize].push(i);
            }
            self.popcount_buckets = Some(buckets);
        }
        Ok(())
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
        let n = fingerprints.len();
        let buckets = popcount_buckets.unwrap_or_else(|| {
            let mut buckets = vec![Vec::new(); 2049];
            for (i, count) in popcounts.iter().copied().enumerate() {
                buckets[count as usize].push(i);
            }
            buckets
        });
        let mut offsets = vec![0usize; 2050];
        let mut original_indices = Vec::with_capacity(n);
        let mut destinations = vec![0usize; n];
        for (population, bucket) in buckets.iter().enumerate() {
            offsets[population] = original_indices.len();
            for &original in bucket {
                destinations[original] = original_indices.len();
                original_indices.push(original);
            }
        }
        offsets[2049] = n;
        // destinations follows each fingerprint as it moves; each swap puts
        // at least one fingerprint in its final position without a second
        // copy of the 256-byte fingerprint array.
        for i in 0..n {
            while destinations[i] != i {
                let target = destinations[i];
                fingerprints.swap(i, target);
                destinations.swap(i, target);
            }
        }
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
    original_indices: Vec<usize>,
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
            while original_indices[i] != i {
                let target = original_indices[i];
                fingerprints.swap(i, target);
                original_indices.swap(i, target);
            }
        }
        let popcounts = fingerprints.iter().map(BitVec2048::popcount).collect();
        PreparedFingerprintIndex {
            fp_type,
            fingerprints,
            popcounts,
            popcount_buckets: None,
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
            // Each population bucket is built in insertion order, and the
            // stable grouping preserves it. All exact scores tie, so the
            // first k equal fingerprints are already the final ranking.
            let start = self.offsets[query_count as usize];
            let end = self.offsets[query_count as usize + 1];
            return (start..end)
                .filter(|&i| self.fingerprints[i] == *query_fp)
                .take(k)
                .map(|i| (self.original_indices[i], 1.0))
                .collect();
        }
        let (lo, hi) = population_bounds(query_count, threshold);
        let eligible = self.offsets[hi as usize + 1] - self.offsets[lo as usize];
        let use_heap = k <= 16 && eligible >= 4096;
        let mut heap = std::collections::BinaryHeap::with_capacity(if use_heap { k } else { 0 });
        let mut scores = Vec::new();
        // Broad threshold searches can pass the screen too often to repay
        // its extra reads. Keep their original full-scan path.
        let query_fold =
            (threshold >= 0.7 && !self.parity_folds.is_empty()).then(|| query_fp.parity_fold_128());
        for population in lo..=hi {
            // Compute the smallest passing intersection once per population,
            // using the same floating-point score as the final result.
            if self.offsets[population as usize] == self.offsets[population as usize + 1] {
                continue;
            }
            let min_intersection = min_passing_intersection(query_count, population, threshold);
            if min_intersection > query_count.min(population) {
                continue;
            }
            // |query XOR candidate| is the sum of their populations minus
            // twice their intersection. Use the same inclusive cutoff here.
            let max_distance = query_count + population - 2 * min_intersection;
            let population_fold = query_fold.filter(|_| max_distance < 128);
            for i in self.offsets[population as usize]..self.offsets[population as usize + 1] {
                if let Some(query_fold) = population_fold {
                    let [a, b] = self.parity_folds[i];
                    let lower_bound =
                        (query_fold[0] ^ a).count_ones() + (query_fold[1] ^ b).count_ones();
                    if lower_bound > max_distance {
                        continue;
                    }
                }
                let fp = &self.fingerprints[i];
                let intersection = query_fp.intersection_popcount(fp);
                if intersection < min_intersection {
                    continue;
                }
                let score = popcount_tanimoto(intersection, query_count, population);
                if score < threshold {
                    continue;
                }
                let hit = (self.original_indices[i], score);
                if use_heap {
                    let hit = HeapHit(hit);
                    if heap.len() < k {
                        heap.push(hit);
                    } else if hit < *heap.peek().expect("nonzero k") {
                        *heap.peek_mut().expect("nonzero k") = hit;
                    }
                } else {
                    scores.push(hit);
                }
            }
        }
        if use_heap {
            scores = heap.into_iter().map(|hit| hit.0).collect();
        }
        rank_top_k(&mut scores, k);
        scores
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

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    fn benzene() -> Molecule {
        parse("c1ccccc1").unwrap()
    }
    fn toluene() -> Molecule {
        parse("Cc1ccccc1").unwrap()
    }
    fn naphthalene() -> Molecule {
        parse("c1ccc2ccccc2c1").unwrap()
    }
    fn ethane() -> Molecule {
        parse("CC").unwrap()
    }

    #[test]
    fn population_sorted_index_preserves_results_and_tie_order() {
        for n in [0usize, 1, 37, 5000] {
            let mut fps = Vec::new();
            for i in 0..n {
                let mut fp = BitVec2048::new();
                for bit in 0..(i % 35) {
                    fp.set((bit * 17 + i % 9) % 2048);
                }
                fps.push(fp);
            }
            let popcounts: Vec<_> = fps.iter().map(BitVec2048::popcount).collect();
            for with_buckets in [false, true] {
                let buckets = with_buckets.then(|| {
                    let mut buckets = vec![Vec::new(); 2049];
                    for (i, &count) in popcounts.iter().enumerate() {
                        buckets[count as usize].push(i);
                    }
                    buckets
                });
                let index = PreparedFingerprintIndex {
                    fp_type: FpType::Ecfp4,
                    fingerprints: fps.clone(),
                    popcounts: popcounts.clone(),
                    popcount_buckets: buckets,
                };
                let sorted = index.clone().into_population_sorted();
                assert_eq!(sorted.len(), n);
                let mut all_bits = BitVec2048::new();
                for bit in 0..2048 {
                    all_bits.set(bit);
                }
                let queries = [
                    BitVec2048::new(),
                    fps.get(n / 2).cloned().unwrap_or_default(),
                    all_bits,
                ];
                for query in queries {
                    for threshold in [
                        0.0,
                        0.5,
                        f64::from_bits(0.5f64.to_bits() + 1),
                        0.7,
                        0.9,
                        0.99,
                        1.0,
                        -1.0,
                        f64::NAN,
                    ] {
                        for k in [0, 1, 10, 16, 17, n + 1] {
                            assert_eq!(
                                sorted.search_fp_threshold(&query, threshold, k),
                                index.search_fp_threshold(&query, threshold, k),
                                "n={n} buckets={with_buckets} threshold={threshold} k={k}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn parity_screen_preserves_boundary_hits_and_rechecks_collisions() {
        let mut query = BitVec2048::new();
        let mut boundary = BitVec2048::new();
        let mut rejected = BitVec2048::new();
        let mut collision = BitVec2048::new();
        for bit in 0..17 {
            query.set(bit);
            if bit < 14 {
                boundary.set(bit);
            }
            collision.set(bit + 128);
            rejected.set(bit + 64);
        }
        for bit in 17..20 {
            boundary.set(bit);
        }
        assert_eq!(query.tanimoto(&boundary), 0.7);
        assert_eq!(query.parity_fold_128(), collision.parity_fold_128());
        let fingerprints: Vec<_> = [collision, boundary, query.clone(), rejected]
            .into_iter()
            .cycle()
            .take(5000)
            .collect();
        let index = PreparedFingerprintIndex {
            fp_type: FpType::Ecfp4,
            popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
            fingerprints,
            popcount_buckets: None,
        };
        let sorted = index.clone().into_population_sorted();
        assert_eq!(sorted.parity_folds.len(), sorted.len());
        for threshold in [0.7, f64::from_bits(0.7f64.to_bits() + 1)] {
            for k in [10, 5000] {
                assert_eq!(
                    sorted.search_fp_threshold(&query, threshold, k),
                    index.search_fp_threshold(&query, threshold, k)
                );
            }
        }
    }

    #[test]
    fn population_sorted_exact_exit_preserves_interleaved_ties() {
        let mut query = BitVec2048::new();
        query.set(1);
        let mut other = BitVec2048::new();
        other.set(2);
        let fingerprints: Vec<_> = (0..9000)
            .map(|i| match i % 3 {
                0 => query.clone(),
                1 => other.clone(),
                _ => BitVec2048::new(),
            })
            .collect();
        let index = PreparedFingerprintIndex {
            fp_type: FpType::Ecfp4,
            popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
            fingerprints,
            popcount_buckets: None,
        };
        let sorted = index.clone().into_population_sorted();
        for query in [query, other, BitVec2048::new()] {
            for k in [0, 1, 10, 16, 17, 1000, 9001] {
                assert_eq!(
                    sorted.search_fp_threshold(&query, 1.0, k),
                    index.search_fp_threshold(&query, 1.0, k)
                );
            }
        }
    }

    #[test]
    fn population_sorted_keeps_near_identical_threshold_boundaries() {
        let mut query = BitVec2048::new();
        let mut near = BitVec2048::new();
        let mut boundary = BitVec2048::new();
        let mut below = BitVec2048::new();
        for bit in 0..1000 {
            query.set(bit);
            if bit < 999 {
                near.set(bit);
            }
            if bit < 990 {
                boundary.set(bit);
            }
            if bit < 989 {
                below.set(bit);
            }
        }
        near.set(1000);
        let fingerprints = vec![near, boundary, query.clone(), below, BitVec2048::new()];
        let index = PreparedFingerprintIndex {
            fp_type: FpType::Ecfp4,
            popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
            fingerprints,
            popcount_buckets: None,
        };
        let sorted = index.clone().into_population_sorted();
        let next = f64::from_bits(0.99f64.to_bits() + 1);
        for (threshold, expected_ids) in [(0.99, vec![2, 0, 1]), (next, vec![2, 0])] {
            let result = sorted.search_fp_threshold(&query, threshold, 10);
            assert_eq!(result, index.search_fp_threshold(&query, threshold, 10));
            assert_eq!(
                result.iter().map(|&(id, _)| id).collect::<Vec<_>>(),
                expected_ids
            );
        }
    }

    #[test]
    fn population_sorted_intersection_cutoffs_match_at_float_boundaries() {
        for query_count in [0usize, 1, 2, 8, 31, 100, 1024, 2048] {
            let mut query = BitVec2048::new();
            for bit in 0..query_count {
                query.set(bit);
            }
            let mut fingerprints = Vec::new();
            for population in [0usize, 1, 2, 8, 31, 100, 1024, 2048] {
                let low = query_count.saturating_add(population).saturating_sub(2048);
                let high = query_count.min(population);
                for intersection in [low, (low + high) / 2, high] {
                    let mut fp = BitVec2048::new();
                    for bit in 0..intersection {
                        fp.set(bit);
                    }
                    for bit in query_count..query_count + population - intersection {
                        fp.set(bit);
                    }
                    fingerprints.push(fp);
                }
            }
            let index = PreparedFingerprintIndex {
                fp_type: FpType::Ecfp4,
                popcounts: fingerprints.iter().map(BitVec2048::popcount).collect(),
                fingerprints,
                popcount_buckets: None,
            };
            let sorted = index.clone().into_population_sorted();
            for fp in &index.fingerprints {
                let score = query.tanimoto(fp);
                for threshold in [
                    score,
                    f64::from_bits(score.to_bits().saturating_sub(1)),
                    f64::from_bits(score.to_bits() + 1),
                ] {
                    assert_eq!(
                        sorted.search_fp_threshold(&query, threshold, 100),
                        index.search_fp_threshold(&query, threshold, 100),
                        "query={query_count}, threshold={threshold}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_nn_self_is_first() {
        let query = benzene();
        let db = vec![ethane(), toluene(), benzene(), naphthalene()];
        let results = nearest_neighbors(&query, &db, 3, FpType::Ecfp4);
        assert!(!results.is_empty());
        // benzene (index 2) should be the closest match to itself
        assert_eq!(results[0].0, 2, "benzene should match itself first");
        assert!(
            (results[0].1 - 1.0).abs() < 1e-9,
            "self-similarity should be 1.0"
        );
    }

    #[test]
    fn test_nn_returns_k_results() {
        let query = benzene();
        let db = vec![ethane(), toluene(), benzene(), naphthalene()];
        let results = nearest_neighbors(&query, &db, 2, FpType::Ecfp4);
        assert!(results.len() <= 2, "should return at most k results");
    }

    #[test]
    fn test_nn_sorted_descending() {
        let query = benzene();
        let db = vec![ethane(), toluene(), benzene(), naphthalene()];
        let results = nearest_neighbors(&query, &db, 4, FpType::Ecfp4);
        for w in results.windows(2) {
            assert!(
                w[0].1 >= w[1].1,
                "results should be sorted by descending Tanimoto"
            );
        }
    }

    #[test]
    fn test_nn_empty_db() {
        let query = benzene();
        let results = nearest_neighbors(&query, &[], 5, FpType::Ecfp4);
        assert!(results.is_empty());
    }

    #[test]
    fn test_nn_k_zero() {
        let query = benzene();
        let db = vec![benzene()];
        let results = nearest_neighbors(&query, &db, 0, FpType::Ecfp4);
        assert!(results.is_empty());
    }

    #[test]
    fn test_nn_from_fp() {
        let query = benzene();
        let db = [ethane(), toluene(), benzene()];
        let query_fp = crate::ecfp::ecfp4(&query);
        let db_fps: Vec<_> = db.iter().map(crate::ecfp::ecfp4).collect();
        let results = nearest_neighbors_from_fp(&query_fp, &db_fps, 3);
        assert!(!results.is_empty());
        assert_eq!(results[0].0, 2, "benzene fp should match itself");
    }

    #[test]
    fn prepared_index_matches_one_shot_search() {
        let query = benzene();
        let db = vec![ethane(), toluene(), benzene(), naphthalene()];
        let expected = nearest_neighbors(&query, &db, 3, FpType::Ecfp4);
        let index = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
        assert_eq!(index.len(), db.len());
        assert!(!index.is_empty());
        assert_eq!(index.fp_type(), FpType::Ecfp4);
        assert_eq!(index.search(&query, 3), expected);
    }

    #[test]
    fn prepared_index_handles_empty_and_zero_k() {
        let query = benzene();
        let empty = PreparedFingerprintIndex::new(&[], FpType::Ecfp4);
        assert!(empty.is_empty());
        assert!(empty.search(&query, 5).is_empty());

        let db = vec![benzene()];
        let index = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
        assert!(index.search(&query, 0).is_empty());
    }

    #[test]
    fn test_nn_maccs_type() {
        // With MACCS keys, benzene and toluene may score identically against
        // a benzene query (methyl adds no unique key). Just verify the top result
        // has a high score and ethane (index 2) scores lower than the aromatic mols.
        let query = benzene();
        let db = vec![toluene(), benzene(), ethane()];
        let results = nearest_neighbors(&query, &db, 3, FpType::Maccs);
        assert!(!results.is_empty());
        // Ethane (index 2) should not be the top hit
        assert_ne!(
            results[0].0, 2,
            "ethane should not be the top MACCS hit for benzene"
        );
        // Top hit should have Tanimoto > 0.5
        assert!(
            results[0].1 > 0.5,
            "top MACCS hit should have Tanimoto > 0.5"
        );
    }

    #[test]
    fn top_k_ties_are_ordered_by_database_index() {
        let query = benzene();
        let db = vec![ethane(), benzene(), benzene(), toluene()];
        let results = nearest_neighbors(&query, &db, 3, FpType::Ecfp4);
        assert_eq!(results[0].0, 1);
        assert_eq!(results[1].0, 2);
    }

    #[test]
    fn prepared_index_supports_fallible_rdkit_ecfp4_profile() {
        let query = benzene();
        let db = vec![ethane(), benzene(), toluene()];
        let index = PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4).unwrap();
        assert_eq!(index.fp_type(), FpType::RdkitEcfp4);
        let results = index.try_search(&query, 3).unwrap();
        assert_eq!(results[0].0, 1);
        assert!((results[0].1 - 1.0).abs() < 1e-9);
    }

    #[test]
    fn threshold_search_is_inclusive_and_keeps_zero_scores_at_zero() {
        let query = benzene();
        let db = vec![ethane(), benzene(), toluene()];
        let index = PreparedFingerprintIndex::new(&db, FpType::Ecfp4);
        let exact = index.search_threshold(&query, 1.0, 10);
        assert_eq!(exact.len(), 1);
        assert_eq!(exact[0].0, 1);

        let zero = index.search_threshold(&query, 0.0, 10);
        assert_eq!(zero.len(), 3);
        assert_eq!(zero[0].0, 1);
        assert!(zero[1].1 >= zero[2].1);
    }

    #[test]
    fn threshold_search_excludes_a_score_one_ulp_below_the_cutoff() {
        // RDKit 2026.09.1: a two-bit query and one-bit candidate have
        // Tanimoto 0.5, which must fail a threshold of nextafter(0.5, 1.0).
        let mut query = BitVec2048::new();
        query.set(1);
        query.set(2);
        let mut candidate = BitVec2048::new();
        candidate.set(1);
        let index = PreparedFingerprintIndex {
            popcount_buckets: None,
            fp_type: FpType::Ecfp4,
            fingerprints: vec![candidate],
            popcounts: vec![1],
        };
        let cutoff = f64::from_bits(0.5_f64.to_bits() + 1);
        assert_eq!(index.search_fp_threshold(&query, 0.5, 1), vec![(0, 0.5)]);
        assert!(index.search_fp_threshold(&query, cutoff, 1).is_empty());
    }

    #[test]
    fn small_top_k_matches_full_ranking_with_ties_and_empty_fingerprints() {
        let mut fps = Vec::new();
        for i in 0..5000 {
            let mut fp = BitVec2048::new();
            for bit in 0..(i % 25) {
                fp.set((bit * 17 + (i % 7)) % 2048);
            }
            fps.push(fp);
        }
        let index = PreparedFingerprintIndex {
            popcount_buckets: None,
            fp_type: FpType::Ecfp4,
            popcounts: fps.iter().map(BitVec2048::popcount).collect(),
            fingerprints: fps,
        };
        for query in [BitVec2048::new(), index.fingerprints[321].clone()] {
            let all = index.search_fp(&query, index.len());
            for k in [1, 2, 10, 16, 17] {
                assert_eq!(index.search_fp(&query, k), all[..k]);
                assert_eq!(index.search_fp_threshold(&query, 0.0, k), all[..k]);
            }
        }
    }

    #[test]
    fn popcount_buckets_follow_appends_across_creation_boundary() {
        let mut index =
            PreparedFingerprintIndex::try_new(&vec![ethane(); 4095], FpType::Ecfp4).unwrap();
        assert!(index.popcount_buckets.is_none());
        index.try_push(&benzene()).unwrap();
        assert_eq!(
            index
                .popcount_buckets
                .as_ref()
                .unwrap()
                .iter()
                .map(Vec::len)
                .sum::<usize>(),
            4096
        );
        index.try_push(&toluene()).unwrap();
        for (i, &count) in index.popcounts.iter().enumerate() {
            assert!(index.popcount_buckets.as_ref().unwrap()[count as usize].contains(&i));
        }
        let query = compute_fp(&benzene(), FpType::Ecfp4).unwrap();
        let all = index.search_fp(&query, index.len());
        let expected: Vec<_> = all.into_iter().filter(|(_, score)| *score >= 0.9).collect();
        assert_eq!(
            index.search_fp_threshold(&query, 0.9, index.len()),
            expected
        );
    }

    #[test]
    fn bucketed_threshold_search_matches_full_ranking() {
        let mut index = PreparedFingerprintIndex {
            fp_type: FpType::Ecfp4,
            fingerprints: Vec::new(),
            popcounts: Vec::new(),
            popcount_buckets: Some(vec![Vec::new(); 2049]),
        };
        for i in 0..5000 {
            let mut fp = BitVec2048::new();
            let count = if i % 20 == 0 { i % 7 } else { 40 + i % 20 };
            for bit in 0..count {
                fp.set((bit * 17 + i % 13) % 2048);
            }
            let popcount = fp.popcount();
            index.popcount_buckets.as_mut().unwrap()[popcount as usize].push(i);
            index.popcounts.push(popcount);
            index.fingerprints.push(fp);
        }
        for query in [BitVec2048::new(), index.fingerprints[40].clone()] {
            let all = index.search_fp(&query, index.len());
            for threshold in [
                0.0,
                0.5,
                0.7,
                f64::from_bits(0.7f64.to_bits() + 1),
                0.9,
                1.0,
            ] {
                for k in [1, 10, 5000] {
                    let expected: Vec<_> = all
                        .iter()
                        .copied()
                        .filter(|(_, score)| *score >= threshold)
                        .take(k)
                        .collect();
                    assert_eq!(index.search_fp_threshold(&query, threshold, k), expected);
                }
            }
        }
    }

    #[test]
    fn threshold_pruning_matches_unfiltered_scores_at_boundaries() {
        let sizes = [0usize, 1, 2, 7, 16, 31, 64, 127, 256, 1024, 2048];
        let mut db = Vec::new();
        for &size in &sizes {
            for offset in [0usize, 11, 500] {
                let mut fp = BitVec2048::new();
                for bit in 0..size {
                    fp.set((bit + offset) % 2048);
                }
                db.push(fp);
            }
        }
        let index = PreparedFingerprintIndex {
            popcount_buckets: None,
            fp_type: FpType::Ecfp4,
            popcounts: db.iter().map(BitVec2048::popcount).collect(),
            fingerprints: db,
        };
        for &size in &sizes {
            let mut query = BitVec2048::new();
            for bit in 0..size {
                query.set(bit);
            }
            let all = index.search_fp(&query, index.len());
            for &(_, score) in &all {
                for threshold in [
                    score,
                    f64::from_bits(score.to_bits().saturating_sub(1)),
                    f64::from_bits(score.to_bits() + 1),
                ] {
                    if !(0.0..=1.0).contains(&threshold) {
                        continue;
                    }
                    let expected: Vec<_> = all
                        .iter()
                        .copied()
                        .filter(|(_, s)| *s >= threshold)
                        .collect();
                    assert_eq!(
                        index.search_fp_threshold(&query, threshold, index.len()),
                        expected,
                        "query size {size}, threshold {threshold}"
                    );
                }
            }
        }
    }

    #[test]
    fn threshold_search_rejects_invalid_thresholds() {
        let query = benzene();
        let index = PreparedFingerprintIndex::new(&[benzene()], FpType::Ecfp4);
        assert!(index.search_threshold(&query, -f64::EPSILON, 10).is_empty());
        assert!(
            index
                .search_threshold(&query, 1.0 + f64::EPSILON, 10)
                .is_empty()
        );
        assert!(index.search_threshold(&query, f64::NAN, 10).is_empty());
    }

    #[test]
    fn top_k_includes_zero_scores_with_stable_database_order() {
        let mut query = BitVec2048::new();
        query.set(1);
        let mut matching = BitVec2048::new();
        matching.set(1);
        let mut disjoint = BitVec2048::new();
        disjoint.set(2);
        let db = [disjoint.clone(), matching, disjoint, BitVec2048::new()];
        let index = PreparedFingerprintIndex {
            popcount_buckets: None,
            fp_type: FpType::Ecfp4,
            fingerprints: db.to_vec(),
            popcounts: db.iter().map(BitVec2048::popcount).collect(),
        };
        let expected = vec![(1, 1.0), (0, 0.0), (2, 0.0), (3, 0.0)];
        assert_eq!(nearest_neighbors_from_fp(&query, &db, 4), expected);
        assert_eq!(index.search_fp(&query, 4), expected);
        assert_eq!(index.search_fp_threshold(&query, 0.0, 4), expected);
        assert_eq!(index.search_fp(&query, 2), expected[..2]);
    }

    #[test]
    fn rdkit_morgan_top_k_retains_disjoint_molecules() {
        // RDKit 2026.09.1 Morgan radius=2, size=2048 gives C/C=1 and
        // C/N=C/O=C/CC=0; top-k must still return the requested four rows.
        let query = parse("C").unwrap();
        let db = ["N", "C", "O", "CC"].map(|s| parse(s).unwrap());
        let index = PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4).unwrap();
        let expected = vec![(1, 1.0), (0, 0.0), (2, 0.0), (3, 0.0)];
        assert_eq!(index.try_search(&query, 4).unwrap(), expected);
        assert_eq!(
            try_nearest_neighbors(&query, &db, 4, FpType::RdkitEcfp4).unwrap(),
            expected
        );
    }

    fn metal_first_ferrocene() -> Molecule {
        // Outside the RDKit-exact Morgan profile: every Fe-C bond starts at
        // the metal, so RDKit sanitization would rewrite the graph.
        parse("[Fe+2]123456789%10.[CH-]1%11C2=C3C4=C5%11.[CH-]6%12C7=C8C9=C%10%12").unwrap()
    }

    #[test]
    fn fallible_profile_errors_report_database_position_and_query() {
        let bad = metal_first_ferrocene();
        let db = vec![benzene(), bad.clone(), toluene()];
        assert!(matches!(
            PreparedFingerprintIndex::try_new(&db, FpType::RdkitEcfp4),
            Err(PreparedFingerprintError::Database { index: 1, .. })
        ));

        let mut index =
            PreparedFingerprintIndex::try_new(&[benzene()], FpType::RdkitEcfp4).unwrap();
        assert!(matches!(
            index.try_push(&bad),
            Err(PreparedFingerprintError::Database { index: 1, .. })
        ));
        assert_eq!(index.len(), 1);
        index.try_push(&toluene()).unwrap();
        assert!(matches!(
            index.try_search(&bad, 2),
            Err(PreparedFingerprintError::Query { .. })
        ));
        assert!(matches!(
            index.try_search_threshold(&bad, 0.5, 2),
            Err(PreparedFingerprintError::Query { .. })
        ));
        let threshold_hits = index.try_search_threshold(&benzene(), 1.0, 2).unwrap();
        assert_eq!(threshold_hits, vec![(0, 1.0)]);

        let sorted = index.into_population_sorted();
        assert_eq!(sorted.fp_type(), FpType::RdkitEcfp4);
        assert!(matches!(
            sorted.try_search(&bad, 2),
            Err(PreparedFingerprintError::Query { .. })
        ));
        assert!(matches!(
            sorted.try_search_threshold(&bad, 0.5, 2),
            Err(PreparedFingerprintError::Query { .. })
        ));
        let all = sorted.try_search(&benzene(), 2).unwrap();
        assert!(matches!(
            sorted.try_population_screen_count(&bad, 0.5),
            Err(PreparedFingerprintError::Query { .. })
        ));
        assert_eq!(
            sorted.try_population_screen_count(&bad, f64::NAN).unwrap(),
            None
        );
        assert_eq!(all.len(), 2);
        assert_eq!(all[0], (0, 1.0));
        assert_eq!(all[1].0, 1);
        assert_eq!(
            sorted.try_search_threshold(&benzene(), 1.0, 2).unwrap(),
            vec![(0, 1.0)]
        );
    }
    #[test]
    fn population_screen_count_matches_brute_force_upper_bounds() {
        let molecules: Vec<_> = ["C", "CC", "CCO", "c1ccccc1", "CCN", "C"]
            .iter()
            .map(|s| chematic_smiles::parse(s).unwrap())
            .collect();
        let prepared = PreparedFingerprintIndex::try_new(&molecules, FpType::RdkitEcfp4).unwrap();
        let sorted = prepared.clone().into_population_sorted();
        for query in &molecules {
            let fp = compute_fp(query, FpType::RdkitEcfp4).unwrap();
            let q = fp.popcount();
            for threshold in [0.0, 0.1, 0.7, 0.9, 1.0] {
                let brute = prepared
                    .popcounts
                    .iter()
                    .filter(|&&p| {
                        let upper = if q == 0 && p == 0 {
                            1.0
                        } else {
                            f64::from(q.min(p)) / f64::from(q.max(p))
                        };
                        upper >= threshold
                    })
                    .count();
                let actual = sorted.population_screen_count(&fp, threshold).unwrap();
                assert_eq!(actual, brute);
                assert_eq!(
                    sorted
                        .try_population_screen_count(query, threshold)
                        .unwrap(),
                    Some(brute)
                );
                assert!(
                    sorted
                        .search_fp_threshold(&fp, threshold, molecules.len())
                        .len()
                        <= actual
                );
            }
            for threshold in [f64::NAN, f64::INFINITY, -0.1, 1.1] {
                assert_eq!(sorted.population_screen_count(&fp, threshold), None);
            }
        }
        let zero = BitVec2048::new();
        assert_eq!(
            sorted.population_screen_count(&zero, 0.0),
            Some(molecules.len())
        );
        assert_eq!(
            sorted.population_screen_count(&zero, 1.0),
            Some(prepared.popcounts.iter().filter(|&&p| p == 0).count())
        );
        let empty = PreparedFingerprintIndex::new(&[], FpType::Ecfp4).into_population_sorted();
        assert_eq!(
            empty.population_screen_count(&BitVec2048::new(), 1.0),
            Some(0)
        );
    }
}
