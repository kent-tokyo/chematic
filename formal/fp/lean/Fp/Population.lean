import Fp.Score

/-!
# Population bounds

Rust `population_bounds(query_count, threshold)` (and the same loop inside
`PreparedFingerprintIndex::search_fp_threshold`) returns an inclusive range
`lo..=hi` of candidate populations. Candidates outside it are skipped without
reading their bits:

```text
lo = 0, hi = 2048
if threshold > 0.0:
  if q == 0: hi = 0
  else:
    while lo < q && lo / q < threshold: lo += 1
    while hi > q && q / hi < threshold: hi -= 1
```

`population_sound`: every candidate whose score reaches the threshold has
its population in `lo..=hi`. The reason is that `min(q, p) / max(q, p)`
bounds the Tanimoto score, and Rust computes that bound with the same
rounded division as the score.
-/

namespace Fp

/-- `while lo < q && fails lo { lo += 1 }` -/
def scanUp (fails : Nat → Bool) (q lo : Nat) : Nat :=
  if lo < q ∧ fails lo = true then scanUp fails q (lo + 1) else lo
termination_by q - lo

/-- `while hi > q && fails hi { hi -= 1 }` -/
def scanDown (fails : Nat → Bool) (q hi : Nat) : Nat :=
  if q < hi ∧ fails hi = true then scanDown fails q (hi - 1) else hi
termination_by hi

theorem scanUp_spec (fails : Nat → Bool) (q : Nat) :
    ∀ lo l, lo ≤ l → l < scanUp fails q lo → l < q ∧ fails l = true := by
  intro lo
  induction lo using scanUp.induct fails q with
  | case1 lo h ih =>
    intro l hl hlt
    rw [scanUp, if_pos h] at hlt
    by_cases e : l = lo
    · subst e; exact h
    · exact ih l (by omega) hlt
  | case2 lo h =>
    intro l hl hlt
    rw [scanUp, if_neg h] at hlt
    omega

theorem scanDown_spec (fails : Nat → Bool) (q : Nat) :
    ∀ hi l, l ≤ hi → scanDown fails q hi < l → q < l ∧ fails l = true := by
  intro hi
  induction hi using scanDown.induct fails q with
  | case1 hi h ih =>
    intro l hl hlt
    rw [scanDown, if_pos h] at hlt
    by_cases e : l = hi
    · subst e; exact h
    · exact ih l (by omega) hlt
  | case2 hi h =>
    intro l hl hlt
    rw [scanDown, if_neg h] at hlt
    omega

/-- Rust `population_bounds(q, threshold)` for fingerprints of `width` bits. -/
def populationBounds (R : Rounding) (width q t : Nat) : Nat × Nat :=
  if R.key 0 1 < t then
    if q = 0 then (0, 0)
    else (scanUp (fun l => decide (R.key l q < t)) q 0,
          scanDown (fun h => decide (R.key q h < t)) q width)
  else (0, width)

/-- **No candidate that passes the threshold is outside the population
range.** -/
theorem population_sound (R : Rounding) {width q p i t : Nat}
    (hp : p ≤ width) (hiq : i ≤ q) (hip : i ≤ p) (hpass : Passes R t i q p) :
    (populationBounds R width q t).1 ≤ p ∧ p ≤ (populationBounds R width q t).2 := by
  unfold Passes at hpass
  unfold populationBounds
  by_cases ht : R.key 0 1 < t
  · rw [if_pos ht]
    by_cases hq : q = 0
    · rw [if_pos hq]
      subst hq
      have hi0 : i = 0 := by omega
      subst hi0
      by_cases hp0 : p = 0
      · subst hp0; exact ⟨Nat.le_refl _, Nat.le_refl _⟩
      · exfalso
        have hpos : 0 < p := Nat.pos_of_ne_zero hp0
        have : score R 0 0 p ≤ R.key 0 1 :=
          score_le_key R (by omega) (by decide) (by simp)
        omega
    · rw [if_neg hq]
      constructor
      · apply Nat.le_of_not_lt
        intro hlt
        obtain ⟨hpq, hf⟩ := scanUp_spec _ q 0 p (Nat.zero_le _) hlt
        have hf : R.key p q < t := of_decide_eq_true hf
        have : score R i q p ≤ R.key p q :=
          score_le_key R (by omega) (by omega)
            (Nat.mul_le_mul hip (by omega))
        omega
      · apply Nat.le_of_not_lt
        intro hlt
        obtain ⟨hqp, hf⟩ := scanDown_spec _ q width p hp hlt
        have hf : R.key q p < t := of_decide_eq_true hf
        have : score R i q p ≤ R.key q p :=
          score_le_key R (by omega) (by omega)
            (Nat.mul_le_mul hiq (by omega))
        omega
  · rw [if_neg ht]
    exact ⟨Nat.zero_le _, hp⟩

end Fp
