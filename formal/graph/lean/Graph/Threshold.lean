import Graph.Maximum

/-!
For three inputs, a common subgraph of at least two inputs occurs in one of
the three pairs. Pairwise optima therefore bound every such candidate.
-/
namespace Graph.Threshold

open Graph.Maximum

def bestOfThree (ab ac bc : Nat) : Nat :=
  max ab (max ac bc)

theorem bestOfThree_bounds (ab ac bc : Nat) :
    ab ≤ bestOfThree ab ac bc ∧
    ac ≤ bestOfThree ab ac bc ∧
    bc ≤ bestOfThree ab ac bc := by
  unfold bestOfThree
  exact ⟨Nat.le_max_left _ _, Nat.le_trans (Nat.le_max_left _ _) (Nat.le_max_right _ _),
    Nat.le_trans (Nat.le_max_right _ _) (Nat.le_max_right _ _)⟩

theorem candidate_bounded (ab ac bc candidate : Nat)
    (hab : candidate ≤ ab ∨ candidate ≤ ac ∨ candidate ≤ bc) :
    candidate ≤ bestOfThree ab ac bc := by
  obtain ⟨h1, h2, h3⟩ := bestOfThree_bounds ab ac bc
  rcases hab with h | h | h
  · exact Nat.le_trans h h1
  · exact Nat.le_trans h h2
  · exact Nat.le_trans h h3

theorem bestOfThree_attained (ab ac bc : Nat) :
    bestOfThree ab ac bc = ab ∨ bestOfThree ab ac bc = ac ∨
      bestOfThree ab ac bc = bc := by
  unfold bestOfThree
  by_cases h : ab ≥ max ac bc
  · exact Or.inl (Nat.max_eq_left h)
  · rw [Nat.max_eq_right (Nat.le_of_not_ge h)]
    by_cases h' : ac ≥ bc
    · exact Or.inr (Or.inl (Nat.max_eq_left h'))
    · exact Or.inr (Or.inr (Nat.max_eq_right (Nat.le_of_not_ge h')))

/-- If the pairwise scores are attained by valid structures, their maximum
is an attained two-of-three result and bounds all such candidates. -/
theorem maximum_of_pair_optima
    (ab ac bc : Nat) (valid : Nat → Prop)
    (hab : valid ab) (hac : valid ac) (hbc : valid bc)
    (upper : ∀ x, valid x → x ≤ ab ∨ x ≤ ac ∨ x ≤ bc) :
    valid (bestOfThree ab ac bc) ∧
      ∀ x, valid x → x ≤ bestOfThree ab ac bc := by
  constructor
  · rcases bestOfThree_attained ab ac bc with h | h | h
    · rw [h]; exact hab
    · rw [h]; exact hac
    · rw [h]; exact hbc
  · intro x hx
    exact candidate_bounded ab ac bc x (upper x hx)

/-- If every pair has an attained maximum and bounds every score valid
for that pair, the maximum of the three pair maxima is precisely an attained
maximum among scores valid for at least one pair. -/
theorem threshold_pair_maximum
    (pairAB pairAC pairBC : Nat → Prop) (ab ac bc : Nat)
    (validAB : pairAB ab) (validAC : pairAC ac) (validBC : pairBC bc)
    (boundAB : ∀ x, pairAB x → x ≤ ab)
    (boundAC : ∀ x, pairAC x → x ≤ ac)
    (boundBC : ∀ x, pairBC x → x ≤ bc) :
    (pairAB (bestOfThree ab ac bc) ∨
      pairAC (bestOfThree ab ac bc) ∨ pairBC (bestOfThree ab ac bc)) ∧
    ∀ x, (pairAB x ∨ pairAC x ∨ pairBC x) → x ≤ bestOfThree ab ac bc := by
  apply maximum_of_pair_optima ab ac bc
    (fun x => pairAB x ∨ pairAC x ∨ pairBC x)
  · exact Or.inl validAB
  · exact Or.inr (Or.inl validAC)
  · exact Or.inr (Or.inr validBC)
  · intro x h
    rcases h with hab | hac | hbc
    · exact Or.inl (boundAB x hab)
    · exact Or.inr (Or.inl (boundAC x hac))
    · exact Or.inr (Or.inr (boundBC x hbc))

/-- For simple graphs of at most six atoms, fifteen is the largest bond
count. One common base preserves atom-first, bond-second ordering across all
three pairs even when the source graphs have different bond counts. -/
def rankSize (atoms bonds : Nat) : Nat := atoms * 16 + bonds

theorem rankSize_le_iff (a b c d : Nat) (hb : b < 16) (hd : d < 16) :
    rankSize a b ≤ rankSize c d ↔ a < c ∨ (a = c ∧ b ≤ d) := by
  unfold rankSize
  omega

end Graph.Threshold
