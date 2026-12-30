import Challenges.Statements

/-!
Each proved main theorem must have exactly the frozen statement in
`Challenges/Statements.lean`. A weakened or changed theorem fails here.
-/

namespace Challenges.Graph.Check

theorem removeAtom_dir_follows_bond : Challenges.Graph.removeAtom_dir_follows_bond :=
  @_root_.Graph.removeAtom_dir_follows_bond
theorem renumber_id : Challenges.Graph.renumber_id := _root_.Graph.renumber_id
theorem checkEmbedding_iff : Challenges.Graph.checkEmbedding_iff := _root_.Graph.checkEmbedding_iff
theorem embedding_iso : Challenges.Graph.embedding_iso := @_root_.Graph.embedding_iso
theorem best_ge_subgraph : Challenges.Graph.best_ge_subgraph :=
  _root_.Graph.Maximum.best_ge_subgraph
theorem optimum_attained : Challenges.Graph.optimum_attained :=
  _root_.Graph.Maximum.optimum_attained
theorem threshold_pair_maximum : Challenges.Graph.threshold_pair_maximum :=
  _root_.Graph.Threshold.threshold_pair_maximum
theorem certified_completion_bound : Challenges.Graph.certified_completion_bound :=
  _root_.Graph.Reach.certified_completion_bound
theorem implied_sound : Challenges.Graph.implied_sound := _root_.Graph.Screen.implied_sound
theorem passes_of_fits : Challenges.Graph.passes_of_fits := @_root_.Graph.Screen.passes_of_fits
theorem required_present : Challenges.Graph.required_present :=
  @_root_.Graph.BondScreen.required_present
theorem atom_required_present : Challenges.Graph.atom_required_present :=
  @_root_.Graph.AtomScreen.required_present
theorem branch_cover : Challenges.Graph.branch_cover := @_root_.Graph.Prune.branch_cover
theorem bond_best_ge_subgraph : Challenges.Graph.bond_best_ge_subgraph :=
  _root_.Graph.Maximum.bond_best_ge_subgraph
theorem bond_optimum_attained : Challenges.Graph.bond_optimum_attained :=
  _root_.Graph.Maximum.bond_optimum_attained
theorem matchRef_iff : Challenges.Graph.matchRef_iff := _root_.Graph.BondMatch.matchRef_iff
theorem onCycle_iff : Challenges.Graph.onCycle_iff := _root_.Graph.Ring.onCycle_iff
theorem checkBasis_sound : Challenges.Graph.checkBasis_sound :=
  @_root_.Graph.CycleSpace.checkBasis_sound
theorem sameCanon_iso : Challenges.Graph.sameCanon_iso := @_root_.Graph.Canon.sameCanon_iso
theorem sameCanonStereo_iso : Challenges.Graph.sameCanonStereo_iso :=
  @_root_.Graph.CanonStereo.sameCanonStereo_iso
theorem sameCanonEZ_iso : Challenges.Graph.sameCanonEZ_iso := @_root_.Graph.CanonEZ.sameCanonEZ_iso
theorem sameCanonEZ_both : Challenges.Graph.sameCanonEZ_both := @_root_.Graph.CanonEZ.sameCanonEZ_both
theorem pruned_min : Challenges.Graph.pruned_min := @_root_.Graph.Orbit.pruned_min

end Challenges.Graph.Check
