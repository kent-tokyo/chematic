import Fp.Score

/-!
# Smallest passing intersection

For each candidate population `p`, Rust `min_passing_intersection(q, p,
threshold)` binary-searches the smallest intersection whose rounded score
reaches the threshold:

```text
lo = 0
hi = if threshold > 0.0 { min(q, p) } else { 0 }
while lo < hi:
  mid = (lo + hi) / 2
  if score(mid, q, p) < threshold { lo = mid + 1 } else { hi = mid }
```

The result `m` is then used twice: candidates with intersection `< m` are
skipped before scoring, and `q + p - 2 m` bounds the Hamming distance for the
parity-fold screen. `minIntersection_sound`: every passing candidate has
intersection at least `m`. `minIntersection_le`: `m ≤ min(q, p)`, so
`q + p - 2 m` does not underflow.
-/

namespace Fp

/-- The binary search, for any pass predicate. -/
def minPassing (passes : Nat → Bool) (lo hi : Nat) : Nat :=
  if lo < hi then
    if passes ((lo + hi) / 2) then minPassing passes lo ((lo + hi) / 2)
    else minPassing passes ((lo + hi) / 2 + 1) hi
  else lo
termination_by hi - lo

theorem minPassing_le (passes : Nat → Bool) :
    ∀ lo hi, lo ≤ hi → minPassing passes lo hi ≤ hi := by
  intro lo hi
  induction lo, hi using minPassing.induct passes with
  | case1 lo hi h hp ih =>
    intro _; rw [minPassing, if_pos h, if_pos hp]
    exact Nat.le_trans (ih (by omega)) (by omega)
  | case2 lo hi h hp ih =>
    intro _; rw [minPassing, if_pos h, if_neg hp]
    exact ih (by omega)
  | case3 lo hi h =>
    intro hle; rw [minPassing, if_neg h]; exact hle

/-- If `passes` is monotone up to `hi` and fails below `lo`, it fails below
the result. -/
theorem minPassing_below (passes : Nat → Bool) :
    ∀ lo hi, (∀ a b, a ≤ b → b ≤ hi → passes a = true → passes b = true) →
      (∀ i, i < lo → passes i = false) →
      ∀ i, i < minPassing passes lo hi → passes i = false := by
  intro lo hi
  induction lo, hi using minPassing.induct passes with
  | case1 lo hi h hp ih =>
    intro mono below i hi'
    rw [minPassing, if_pos h, if_pos hp] at hi'
    exact ih (fun a b hab hb => mono a b hab (by omega)) below i hi'
  | case2 lo hi h hp ih =>
    intro mono below i hi'
    rw [minPassing, if_pos h, if_neg hp] at hi'
    apply ih mono _ i hi'
    intro j hj
    by_cases hjl : j < lo
    · exact below j hjl
    · cases hpj : passes j with
      | false => rfl
      | true =>
        exact absurd (mono j _ (by omega) (by omega) hpj) hp
  | case3 lo hi h =>
    intro _ below i hi'
    rw [minPassing, if_neg h] at hi'
    exact below i hi'

/-- Rust `min_passing_intersection(q, p, threshold)`. -/
def minIntersection (R : Rounding) (q p t : Nat) : Nat :=
  minPassing (fun i => decide (t ≤ score R i q p)) 0 (if R.key 0 1 < t then min q p else 0)

theorem minIntersection_le (R : Rounding) (q p t : Nat) :
    minIntersection R q p t ≤ min q p := by
  unfold minIntersection
  split
  · exact minPassing_le _ 0 _ (Nat.zero_le _)
  · exact Nat.le_trans (minPassing_le _ 0 0 (Nat.le_refl 0)) (Nat.zero_le _)

/-- **No passing candidate has an intersection below the cutoff.** -/
theorem minIntersection_sound (R : Rounding) {i q p t : Nat}
    (hpass : Passes R t i q p) :
    minIntersection R q p t ≤ i := by
  apply Nat.le_of_not_lt
  intro hlt
  have hf := minPassing_below (fun i => decide (t ≤ score R i q p)) 0
    (if R.key 0 1 < t then min q p else 0) ?_ (fun _ h => absurd h (Nat.not_lt_zero _)) i hlt
  · exact absurd (show t ≤ score R i q p from hpass) (of_decide_eq_false hf)
  · intro a b hab hb ha
    have ha : t ≤ score R a q p := of_decide_eq_true ha
    have hbq : b ≤ min q p := by split at hb <;> omega
    exact decide_eq_true (Nat.le_trans ha (score_mono R hab (by omega) (by omega)))

end Fp
