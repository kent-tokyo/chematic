# Lean 4 proofs and differential tests for fingerprint similarity search

Status: **experimental**, third project after [kekule](../kekule/README.md)
and [graph](../graph/README.md). Not part of the workspace, not a required CI
check, not shipped in any package. Same model: proofs about a Lean reference
model, plus a Rust harness whose results Lean judges.

The subject is the Tanimoto threshold and top-k search in
`crates/chematic-fp/src/search.rs`. To be fast, it skips most fingerprints
without scoring them. The question is whether a skipped fingerprint could
ever have been a hit.

## The pruning steps

`PopulationSortedFingerprintIndex::search_fp_threshold` (threshold below 1.0):

1. **Population range.** `population_bounds(q, threshold)` keeps candidate
   populations `p` with `min(q, p) / max(q, p) >= threshold` (linear scans,
   with the same rounded division as the score). `PreparedFingerprintIndex`
   uses the same range to pick popcount buckets.
2. **Smallest passing intersection.** For each population,
   `min_passing_intersection` binary-searches the smallest intersection `m`
   whose rounded score passes. Candidates with intersection `< m` are dropped.
3. **128-bit parity fold.** For indexes of at least 4096 fingerprints,
   thresholds from 0.7 and `q + p - 2m < 128`, the XOR of the two 128-bit
   folds (`parity_fold_128`) is compared with `q + p - 2m` before the full
   intersection is read.
4. **Ranking.** Hits are ranked by score descending, then index ascending,
   with a bounded heap for small `k` or `select_nth_unstable` plus a sort.

Threshold 1.0 has its own path: the query's popcount bucket in database
order, keep fingerprints equal to the query, stop after `k`.

## What is proved (Lean, about the model)

| Theorem | Statement |
| --- | --- |
| `population_sound` | A candidate whose rounded score reaches the threshold has its population in the range. |
| `minIntersection_sound` | It has intersection at least `m`; `minIntersection_le`: `m <= min(q, p)`. |
| `fold_dist_le` | The fold distance never exceeds the Hamming distance; with `dist_add_inter` (distance `= q + p - 2·intersection`) the fold screen never drops a hit. |
| `keep_iff` | A candidate survives all screens **exactly** when its score passes, whether or not the fold screen is on. |
| `threshold_search_eq` | The pruned search, visiting candidates in any order, returns the same top `k` as scoring every fingerprint (`topK_perm`). |
| `threshold_search_bounded_eq` | The same with the bounded heap (`bounded_eq_topK`, `rank_topK`). |
| `exact_path_eq` | The threshold-1.0 path equals the full ranking at 1.0: only identical fingerprints score 1.0 (`one_le_score_iff`, `eq_of_inter`) and they tie, so database order is rank order. |

Supporting results: `score_mono` (the rounded score grows with the
intersection).

**Floating point.** Rust compares f64 scores. The model replaces a double by
its order key (for nonnegative doubles, the bit pattern orders like the value)
and assumes two facts about IEEE 754 division, packaged as `Fp.Rounding`:
it is monotone, and `i / u` with `i < u <= 4096` rounds below 1.0. Counts are
at most 2048, so they convert exactly and every quotient Rust forms has
denominator at most 4096. `fp-check float-facts` checks both facts on Lean's
`Float` (binary64) for all 5,100,021 fractions in `[0, 1]` with denominator at
most 4096, walking the Farey sequence in increasing order.

No `sorry`; the theorems use only `propext`, `Classical.choice` and
`Quot.sound` (`formal/audit.sh fp`). No Mathlib.

## What is tested (Rust against Lean)

`harness/` builds both Rust indexes from raw fingerprints (through the public
snapshot reader) and prints every search with the exact f64 bits of each
score. `fp-check search` scores every fingerprint, ranks and compares:
`FALSE_NEGATIVE` (Rust dropped a hit), `FALSE_POSITIVE`, `MISMATCH` (order or
score bits).

* `search SEED 5000 256`, seeds 1-3: 5,000 fingerprints, half of them copies
  of the queries with 0-12 flipped bits or "fold twins" (one bit moved to the
  same offset in another 128-bit block: same population and fold, different
  bits), against 256 queries; thresholds 0,
  0.35, 0.7, 0.85, 1.0 and, per query, four observed scores together with the
  doubles just above and below each; `k` = 1, 5, 16, 17, 100; plus plain top-k.
  Per seed: 1.28 million query/fingerprint pairs, about 44,800 searches.
* `small`: every fingerprint on 8 bits placed two per 128-bit block in four
  blocks (so the fold merges them), each stored 16 times (ties), against all
  256 queries, at every score `i / u` with `u <= 16` and the doubles on either
  side.
* `mutate-search.sh`: five wrong variants of `search.rs` (population bound,
  fold screen and binary search off by one at the boundary, ties in the wrong
  order, threshold-1.0 path trusting an equal fold without comparing bits)
  must each be reported.

## Not covered

* The Rust code itself is not proved; it is compared with the model.
* `nearest_neighbors*` without a threshold and the snapshot, segmented and
  batch searches in other files (`snapshot_scan.rs` and others) are not
  modeled.
* Invalid thresholds (NaN, outside `[0, 1]`) and `k = 0` return early in Rust
  and are not modeled.

## Running

```sh
formal/fp/run.sh            # proofs, float facts, differential test, mutants (~3 min)
FP_MUTANT=0 formal/fp/run.sh
formal/audit.sh fp          # axioms and statement lock
```

| Path | What |
| --- | --- |
| `lean/Fp/Score.lean` | `Rounding`, the rounded score, `score_mono` |
| `lean/Fp/Population.lean` | Population range, `population_sound` |
| `lean/Fp/MinIntersection.lean` | Binary search, `minIntersection_sound` |
| `lean/Fp/Bits.lean` | Bit lists, popcount, intersection, distance, parity fold |
| `lean/Fp/TopK.lean` | Ranking, top `k`, bounded selection |
| `lean/Fp/Search.lean` | Per-candidate screens and the whole threshold search |
| `lean/Fp/Exact.lean` | The threshold-1.0 path |
| `lean/Challenges/` | Frozen statements of the main theorems (see [formal/README.md](../README.md)) |
| `lean/Main.lean` | `fp-check float-facts` and `fp-check search` |
| `harness/` | Standalone Rust binary (own `[workspace]`) |
| `run.sh`, `mutate-search.sh`, `mutants.py` | Driver and mutation check |
