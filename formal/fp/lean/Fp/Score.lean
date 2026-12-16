/-!
# The Tanimoto score as Rust computes it

`crates/chematic-fp/src/search.rs` scores a candidate from three counts:
the intersection `i`, the query population `q` and the candidate population
`p`, as the f64 quotient `i / (q + p - i)` (and `1.0` when the union is
empty). All three counts are at most 2048, so they convert to f64 exactly and
the only rounding is that of one division.

The model does not use floating point. A double is replaced by its **order
key**: for nonnegative finite doubles, the bit pattern read as an unsigned
integer orders exactly like the value, so every comparison Rust makes
(`score < threshold`, `score >= threshold`, ranking) is a comparison of
keys. `Rounding` packages the two facts about IEEE 754 division the proofs
need:

* `mono`: correct rounding is monotone, so a smaller exact quotient never
  gives a larger double;
* `below_one`: a quotient `i / u` with `i < u ≤ 4096` rounds strictly below
  `1.0` (its distance from 1 is at least `1/4096`, far above half an ulp).

`fp-check float-facts` checks both on Lean's own `Float` (IEEE binary64) for
every fraction with denominator at most 4096, in increasing order of value.
-/

namespace Fp

/-- Order keys of rounded quotients `a / b`, with the properties of IEEE
754 round-to-nearest division that the proofs use. -/
structure Rounding where
  key : Nat → Nat → Nat
  mono : ∀ {a b c d : Nat}, 0 < b → 0 < d → a * d ≤ c * b → key a b ≤ key c d
  below_one : ∀ {i u : Nat}, i < u → u ≤ 4096 → key i u < key 1 1

/-- Rust `popcount_tanimoto(intersection, query_count, population)`. -/
def score (R : Rounding) (i q p : Nat) : Nat :=
  if q + p - i = 0 then R.key 1 1 else R.key i (q + p - i)

/-- Rust compares `score >= threshold`; `t` is the threshold's key. -/
def Passes (R : Rounding) (t i q p : Nat) : Prop := t ≤ score R i q p

/-- `threshold > 0.0`: the key of `0.0` is the key of `0 / 1`. -/
def Positive (R : Rounding) (t : Nat) : Prop := R.key 0 1 < t

theorem key_eq_one (R : Rounding) {u : Nat} (hu : 0 < u) : R.key u u = R.key 1 1 :=
  Nat.le_antisymm (R.mono hu (by decide) (by simp)) (R.mono (by decide) hu (by simp))

/-- The score of a candidate is at most the key of `a / b` whenever the
exact quotient is, provided the union is nonempty. -/
theorem score_le_key (R : Rounding) {i q p a b : Nat} (hu : 0 < q + p - i) (hb : 0 < b)
    (h : i * b ≤ a * (q + p - i)) : score R i q p ≤ R.key a b := by
  unfold score
  rw [if_neg (Nat.ne_of_gt hu)]
  exact R.mono hu hb h

/-- The score grows with the intersection, for intersections that fit. -/
theorem score_mono (R : Rounding) {i j q p : Nat} (hij : i ≤ j) (hjq : j ≤ q) (hjp : j ≤ p) :
    score R i q p ≤ score R j q p := by
  unfold score
  by_cases hj : q + p - j = 0
  · have : q = 0 ∧ p = 0 := by omega
    have : i = j := by omega
    subst this; exact Nat.le_refl _
  · by_cases hi : q + p - i = 0
    · omega
    · rw [if_neg hi, if_neg hj]
      apply R.mono (Nat.pos_of_ne_zero hi) (Nat.pos_of_ne_zero hj)
      rw [Nat.mul_sub, Nat.mul_sub, Nat.mul_comm j i]
      have := Nat.mul_le_mul_right (q + p) hij
      omega

end Fp
