import Fp.Population
import Fp.MinIntersection
import Fp.Bits
import Fp.TopK

/-!
# Threshold search: pruning never drops a hit

Model of `PopulationSortedFingerprintIndex::search_fp_threshold` in
`crates/chematic-fp/src/search.rs`. A fingerprint is a list of `n` blocks of
`w` bits (`n = 16`, `w = 128` in Rust) and its bits are the concatenation of
the blocks. For a query `QA` and threshold key `t`, Rust visits candidates by
population and drops a candidate as soon as one of these fails:

1. its population is in `population_bounds(q, threshold)`;
2. `min_passing_intersection` does not exceed `min(q, p)`;
3. when the parity screen is on, the distance between the 128-bit folds is
   at most `q + p - 2 m`;
4. its intersection is at least `m`;
5. its rounded score is at least the threshold.

Only 5 decides the answer; 1 to 4 are shortcuts. `keep_iff` proves that a
candidate survives 1 to 5 **exactly** when it passes 5, for every choice of
when the parity screen is on (Rust uses it for large indexes, thresholds
from 0.7 and `q + p - 2m < 128`). `threshold_search_eq` lifts this to the
result: the pruned search, visiting candidates in any order, returns the same
top `k` as scoring every fingerprint; with a bounded heap too
(`threshold_search_bounded_eq`).

`exact_path_eq` covers the separate threshold-1.0 path: Rust takes the
population bucket of the query in database order, keeps fingerprints whose
fold and bits equal the query's, stops after `k` and reports `1.0`. This
equals the full ranking because only identical fingerprints reach `1.0`
and they all tie, so database order is rank order.
-/

namespace Fp

/-- A database entry: result index and fingerprint blocks. -/
abbrev Entry := Nat × List Bits

def Uniform (n w : Nat) (B : List Bits) : Prop := B.length = n ∧ ∀ b ∈ B, b.length = w

theorem length_flatten_uniform {n w : Nat} : ∀ {B : List Bits}, Uniform n w B →
    B.flatten.length = n * w
  | [], ⟨h, _⟩ => by simp [← h]
  | b :: B, ⟨h, hb⟩ => by
    have ih := length_flatten_uniform (B := B) (n := n - 1) (w := w)
      ⟨by simp at h; omega, fun x hx => hb x (by simp [hx])⟩
    simp only [List.flatten_cons, List.length_append, ih, hb b (by simp)]
    simp at h
    rw [← h, Nat.add_mul, Nat.one_mul, Nat.add_comm]
    simp

/-- The score of `B` against query `QA`. -/
def candScore (R : Rounding) (QA B : List Bits) : Nat :=
  score R (inter QA.flatten B.flatten) (pop QA.flatten) (pop B.flatten)

/-- Rust's per-candidate checks 1-5 (see the module comment). -/
def keep (R : Rounding) (w width t : Nat) (useFold : Bool) (QA B : List Bits) : Bool :=
  let q := pop QA.flatten
  let p := pop B.flatten
  let i := inter QA.flatten B.flatten
  let m := minIntersection R q p t
  decide ((populationBounds R width q t).1 ≤ p ∧ p ≤ (populationBounds R width q t).2) &&
    !decide (min q p < m) &&
    (!useFold || decide (dist (fold w QA) (fold w B) ≤ q + p - 2 * m)) &&
    decide (m ≤ i) && decide (t ≤ score R i q p)

/-- **A candidate survives every screen exactly when its score passes.** -/
theorem keep_iff (R : Rounding) {n w width t : Nat} (useFold : Bool) {QA B : List Bits}
    (hQ : Uniform n w QA) (hB : Uniform n w B) (hw : n * w ≤ width) :
    keep R w width t useFold QA B = true ↔ t ≤ candScore R QA B := by
  have hlen : QA.flatten.length = B.flatten.length := by
    rw [length_flatten_uniform hQ, length_flatten_uniform hB]
  have hp : pop B.flatten ≤ width := by
    have : pop B.flatten ≤ B.flatten.length := List.countP_le_length
    rw [length_flatten_uniform hB] at this; omega
  have hiq := inter_le_left QA.flatten B.flatten
  have hip := inter_le_right QA.flatten B.flatten
  unfold keep candScore
  simp only [Bool.and_eq_true, decide_eq_true_eq, Bool.not_eq_true', decide_eq_false_iff_not,
    Bool.or_eq_true]
  constructor
  · intro h; exact h.2
  · intro hpass
    have hb := population_sound R hp hiq hip hpass
    have hm := minIntersection_sound R hpass
    have hle := minIntersection_le R (pop QA.flatten) (pop B.flatten) t
    have hd := dist_add_inter hlen
    have hf := fold_dist_le w QA B (by rw [hQ.1, hB.1]) hQ.2 hB.2
    refine ⟨⟨⟨⟨hb, by omega⟩, ?_⟩, hm⟩, hpass⟩
    cases useFold
    · exact Or.inl rfl
    · exact Or.inr (by omega)

/-- Every candidate scored, in database order. -/
def fullHits (R : Rounding) (t : Nat) (QA : List Bits) (db : List Entry) : List Hit :=
  (db.filter fun e => decide (t ≤ candScore R QA e.2)).map fun e => (e.1, candScore R QA e.2)

/-- The candidates Rust keeps, in the order it visits them. -/
def prunedHits (R : Rounding) (w width t : Nat) (useFold : Nat → Bool) (QA : List Bits)
    (order : List Entry) : List Hit :=
  (order.filter fun e => keep R w width t (useFold (pop e.2.flatten)) QA e.2).map
    fun e => (e.1, candScore R QA e.2)

theorem prunedHits_eq (R : Rounding) {n w width t : Nat} (useFold : Nat → Bool)
    {QA : List Bits} (hQ : Uniform n w QA) (hw : n * w ≤ width) {order : List Entry}
    (hu : ∀ e ∈ order, Uniform n w e.2) :
    prunedHits R w width t useFold QA order = fullHits R t QA order := by
  unfold prunedHits fullHits
  congr 1
  apply List.filter_congr
  intro e he
  rw [Bool.eq_iff_iff, keep_iff R _ hQ (hu e he) hw, decide_eq_true_iff]

theorem nodup_fullHits (R : Rounding) (t : Nat) (QA : List Bits) {db : List Entry}
    (hn : (db.map Prod.fst).Nodup) : ((fullHits R t QA db).map Prod.fst).Nodup := by
  unfold fullHits
  rw [List.map_map]
  exact (List.Sublist.map _ List.filter_sublist).nodup hn

/-- **Pruned threshold search = full scan.** Rust visits the database in a
different order (`order`, a permutation of `db`); the top `k` is the same. -/
theorem threshold_search_eq (R : Rounding) {n w width t : Nat} (useFold : Nat → Bool)
    (k : Nat) {QA : List Bits} {db order : List Entry}
    (hQ : Uniform n w QA) (hw : n * w ≤ width) (hu : ∀ e ∈ db, Uniform n w e.2)
    (hn : (db.map Prod.fst).Nodup) (hperm : order.Perm db) :
    topK k (prunedHits R w width t useFold QA order) = topK k (fullHits R t QA db) := by
  rw [prunedHits_eq R useFold hQ hw (fun e he => hu e (hperm.mem_iff.mp he))]
  apply topK_perm k
  · unfold fullHits; exact (hperm.filter _).map _
  · exact nodup_fullHits R t QA ((hperm.map Prod.fst).nodup_iff.mpr hn)

/-- The same with the bounded heap used for small `k`. -/
theorem threshold_search_bounded_eq (R : Rounding) {n w width t : Nat} (useFold : Nat → Bool)
    (k : Nat) {QA : List Bits} {db order : List Entry}
    (hQ : Uniform n w QA) (hw : n * w ≤ width) (hu : ∀ e ∈ db, Uniform n w e.2)
    (hn : (db.map Prod.fst).Nodup) (hperm : order.Perm db) :
    rank (bounded k (prunedHits R w width t useFold QA order)) =
      topK k (fullHits R t QA db) := by
  have hn' : ((prunedHits R w width t useFold QA order).map Prod.fst).Nodup := by
    rw [prunedHits_eq R useFold hQ hw (fun e he => hu e (hperm.mem_iff.mp he))]
    exact nodup_fullHits R t QA ((hperm.map Prod.fst).nodup_iff.mpr hn)
  rw [bounded_eq_topK, rank_topK k hn', threshold_search_eq R useFold k hQ hw hu hn hperm]

end Fp
