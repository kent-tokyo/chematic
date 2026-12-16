import Fp.Search

/-!
# The threshold-1.0 path

For `threshold == 1.0`, `PopulationSortedFingerprintIndex::search_fp_threshold`
does not score at all: it walks the population bucket of the query (built in
database order), keeps fingerprints whose 128-bit fold and then whose bits
equal the query's, stops after `k` and reports `1.0` for each.

`exact_path_eq`: this is the top `k` of the full scan with threshold `1.0`,
for fingerprints of at most 2048 bits (so a union has at most 4096 bits and
`Rounding.below_one` applies) whose result indices are in increasing order.
-/

namespace Fp

theorem flatten_inj {w : Nat} : ∀ {A B : List Bits}, A.length = B.length →
    (∀ b ∈ A, b.length = w) → (∀ b ∈ B, b.length = w) → A.flatten = B.flatten → A = B
  | [], [], _, _, _, _ => rfl
  | a :: A, b :: B, hl, hA, hB, h => by
    simp only [List.flatten_cons] at h
    obtain ⟨h1, h2⟩ := List.append_inj h (by rw [hA a (by simp), hB b (by simp)])
    rw [h1, flatten_inj (by simpa using hl) (fun x hx => hA x (by simp [hx]))
      (fun x hx => hB x (by simp [hx])) h2]

/-- Only an identical fingerprint scores `1.0` or more. -/
theorem one_le_score_iff (R : Rounding) {a b : Bits} (hl : a.length = b.length)
    (h2048 : a.length ≤ 2048) :
    R.key 1 1 ≤ score R (inter a b) (pop a) (pop b) ↔ a = b := by
  have hiq := inter_le_left a b
  have hip := inter_le_right a b
  have hpa : pop a ≤ a.length := List.countP_le_length
  have hpb : pop b ≤ b.length := List.countP_le_length
  constructor
  · intro h
    unfold score at h
    split at h
    · exact eq_of_inter hl (by omega) (by omega)
    · rename_i hu
      by_cases hlt : inter a b < pop a + pop b - inter a b
      · exact absurd (R.below_one hlt (by omega)) (Nat.not_lt.mpr h)
      · exact eq_of_inter hl (by omega) (by omega)
  · rintro rfl
    rw [inter_self]
    unfold score
    split
    · exact Nat.le_refl _
    · rename_i hu
      have h1 : pop a + pop a - pop a = pop a := by omega
      rw [h1]
      exact Nat.le_of_eq (key_eq_one R (u := pop a) (by omega)).symm

theorem score_self (R : Rounding) (a : Bits) :
    score R (inter a a) (pop a) (pop a) = R.key 1 1 := by
  rw [inter_self]
  unfold score
  split
  · rfl
  · rename_i hu
    have h1 : pop a + pop a - pop a = pop a := by omega
    rw [h1]
    exact key_eq_one R (u := pop a) (by omega)

/-- The candidates Rust's threshold-1.0 path returns. -/
def exactPath (R : Rounding) (w k : Nat) (useFold : Bool) (QA : List Bits)
    (bucket : List Entry) : List Hit :=
  (((bucket.filter fun e => !useFold || fold w e.2 == fold w QA).filter
      fun e => e.2.flatten == QA.flatten).take k).map fun e => (e.1, R.key 1 1)

/-- **The threshold-1.0 path equals the full ranking.** `bucket` is the
database restricted to the query's population, in database order. -/
theorem exact_path_eq (R : Rounding) {n w : Nat} (useFold : Bool) (k : Nat)
    {QA : List Bits} {db : List Entry} (hQ : Uniform n w QA) (hw : n * w ≤ 2048)
    (hu : ∀ e ∈ db, Uniform n w e.2) (hsorted : (db.map Prod.fst).Pairwise (· < ·)) :
    exactPath R w k useFold QA (db.filter fun e => pop e.2.flatten == pop QA.flatten) =
      topK k (fullHits R (R.key 1 1) QA db) := by
  -- Which entries pass, and with what score.
  have hpass : ∀ e ∈ db, R.key 1 1 ≤ candScore R QA e.2 ↔ e.2 = QA := by
    intro e he
    have hl : QA.flatten.length = e.2.flatten.length := by
      rw [length_flatten_uniform hQ, length_flatten_uniform (hu e he)]
    unfold candScore
    rw [one_le_score_iff R hl (by rw [length_flatten_uniform hQ]; exact hw)]
    constructor
    · intro h; exact (flatten_inj (by rw [hQ.1, (hu e he).1]) hQ.2 (hu e he).2 h).symm
    · rintro rfl; rfl
  have hscore : ∀ e ∈ db, e.2 = QA → candScore R QA e.2 = R.key 1 1 := by
    intro e he h
    subst h
    exact score_self R _
  -- The full scan keeps exactly the entries equal to the query, all at 1.0.
  have hfull : fullHits R (R.key 1 1) QA db =
      (db.filter fun e => e.2 == QA).map fun e => (e.1, R.key 1 1) := by
    unfold fullHits
    have hf : db.filter (fun e => decide (R.key 1 1 ≤ candScore R QA e.2)) =
        db.filter (fun e => e.2 == QA) :=
      List.filter_congr (fun e he => by rw [Bool.eq_iff_iff, decide_eq_true_iff, hpass e he, beq_iff_eq])
    rw [hf]
    apply List.map_congr_left
    intro e he
    have ⟨he, heq⟩ := List.mem_filter.mp he
    rw [hscore e he (beq_iff_eq.mp heq)]
  -- Rust's filters select the same entries in the same order.
  have hpath : ((db.filter fun e => pop e.2.flatten == pop QA.flatten).filter
      fun e => !useFold || fold w e.2 == fold w QA).filter
        (fun e => e.2.flatten == QA.flatten) = db.filter fun e => e.2 == QA := by
    simp only [List.filter_filter]
    apply List.filter_congr
    intro e he
    by_cases h : e.2 = QA
    · simp [h]
    · have : (e.2.flatten == QA.flatten) = false := by
        rw [beq_eq_false_iff_ne]
        exact fun hf => h (flatten_inj (by rw [hQ.1, (hu e he).1]) (hu e he).2 hQ.2 hf)
      simp [this, h]
  -- Equal scores in increasing index order are already ranked.
  have hsub : (db.filter fun e => e.2 == QA).Sublist db := List.filter_sublist
  have hranked : List.Pairwise Before ((db.filter fun e => e.2 == QA).map
      fun e => (e.1, R.key 1 1)) := by
    rw [List.pairwise_map]
    have := List.Pairwise.sublist (hsub.map Prod.fst) hsorted
    rw [List.pairwise_map] at this
    exact this.imp fun h => Or.inr ⟨rfl, h⟩
  have hnodup : (((db.filter fun e => e.2 == QA).map fun e => (e.1, R.key 1 1)).map
      Prod.fst).Nodup := by
    rw [List.map_map]
    exact (List.Pairwise.sublist (hsub.map Prod.fst) hsorted).imp Nat.ne_of_lt
  unfold exactPath topK
  rw [hpath, hfull, rank_of_sorted hranked hnodup, List.map_take]

end Fp
