import Challenges.Statements

/-!
Each proved main theorem must have exactly the frozen statement in
`Challenges/Statements.lean`. A weakened or changed theorem fails here.
-/

namespace Challenges.Fp.Check

theorem population_sound : Challenges.Fp.population_sound := @_root_.Fp.population_sound
theorem minIntersection_sound : Challenges.Fp.minIntersection_sound :=
  @_root_.Fp.minIntersection_sound
theorem fold_dist_le : Challenges.Fp.fold_dist_le := _root_.Fp.fold_dist_le
theorem keep_iff : Challenges.Fp.keep_iff := @_root_.Fp.keep_iff
theorem threshold_search_eq : Challenges.Fp.threshold_search_eq :=
  @_root_.Fp.threshold_search_eq
theorem threshold_search_bounded_eq : Challenges.Fp.threshold_search_bounded_eq :=
  @_root_.Fp.threshold_search_bounded_eq
theorem exact_path_eq : Challenges.Fp.exact_path_eq := @_root_.Fp.exact_path_eq

end Challenges.Fp.Check
