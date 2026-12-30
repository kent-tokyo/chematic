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
theorem angle_deriv : Challenges.Geom.angle_deriv := @_root_.Geom.Angular.angle_deriv
theorem angle_linear_deriv : Challenges.Geom.angle_linear_deriv := @_root_.Geom.Angular.angle_linear_deriv
theorem stbn_deriv : Challenges.Geom.stbn_deriv := @_root_.Geom.Angular.stbn_deriv
theorem oop_deriv : Challenges.Geom.oop_deriv := @_root_.Geom.Angular.oop_deriv
theorem torsion_deriv : Challenges.Geom.torsion_deriv := @_root_.Geom.Angular.torsion_deriv
theorem torsion_sin_form : Challenges.Geom.torsion_sin_form := @_root_.Geom.Angular.torsion_sin_form
theorem cos_deriv : Challenges.Geom.cos_deriv := @_root_.Geom.Angular.cos_deriv
theorem torsion_chain : Challenges.Geom.torsion_chain := @_root_.Geom.Angular.torsion_chain
theorem vol_affine : Challenges.Geom.vol_affine := @_root_.Geom.vol_affine
theorem dihedral_dot_motion : Challenges.Geom.dihedral_dot_motion :=
  @_root_.Geom.dihedral_dot_motion
theorem mem_images : Challenges.Geom.mem_images := @_root_.Geom.Periodic.mem_images
theorem image_range : Challenges.Geom.image_range := @_root_.Geom.Periodic.image_range
theorem min_image_global : Challenges.Geom.min_image_global :=
  @_root_.Geom.Periodic.min_image_global
theorem bins_adjacent : Challenges.Geom.bins_adjacent := @_root_.Geom.Periodic.bins_adjacent

end Challenges.Geom.Check
