import Challenges.Statements

/-!
Each proved main theorem must have exactly the frozen statement in
`Challenges/Statements.lean`. A weakened or changed theorem fails here.
-/

namespace Challenges.Geom.Check

theorem fits_invariant : Challenges.Geom.fits_invariant := @_root_.Geom.fits_invariant
theorem translate_bound : Challenges.Geom.translate_bound := @_root_.Geom.translate_bound
theorem translate_attained : Challenges.Geom.translate_attained :=
  @_root_.Geom.translate_attained
theorem smooth_sound : Challenges.Geom.smooth_sound := @_root_.Geom.Smooth.smooth_sound
theorem smooth_none : Challenges.Geom.smooth_none := @_root_.Geom.Smooth.smooth_none
theorem bond_deriv : Challenges.Geom.bond_deriv := @_root_.Geom.Mmff.bond_deriv
theorem vdw_deriv : Challenges.Geom.vdw_deriv := @_root_.Geom.Mmff.vdw_deriv
theorem ele_const_deriv : Challenges.Geom.ele_const_deriv := @_root_.Geom.Mmff.ele_const_deriv
theorem ele_dist_deriv : Challenges.Geom.ele_dist_deriv := @_root_.Geom.Mmff.ele_dist_deriv
theorem vol_affine : Challenges.Geom.vol_affine := @_root_.Geom.vol_affine
theorem dihedral_dot_motion : Challenges.Geom.dihedral_dot_motion :=
  @_root_.Geom.dihedral_dot_motion

end Challenges.Geom.Check
