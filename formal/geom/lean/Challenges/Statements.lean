import Geom

/-!
# Frozen statements of the main 3D geometry theorems

Each `def` restates one `main` theorem of `formal/catalog.json` as a `Prop`,
written here and not imported from the proof. `Challenges/Check.lean`
requires the proved theorem to have exactly this type, so weakening a theorem
in `Geom/` fails the build. See formal/README.md.
-/

namespace Challenges.Geom
open _root_.Geom

def fits_invariant : Prop :=
  ∀ {xs ys : List V3} {v : Rat} {P Q : M3} (s u : V3), Rot P → Rot Q →
    (Fits (xs.map (motion P s)) (ys.map (motion Q u)) v ↔ Fits xs ys v)

def translate_bound : Prop :=
  ∀ (t : V3) (ds : List V3),
    ds.length * nsqSum ds - (vsum ds).nsq ≤ ds.length * nsqSum (shift t ds)

def translate_attained : Prop :=
  ∀ (ds : List V3), ds ≠ [] →
    ds.length * nsqSum (shift (V3.smul (-1 / ds.length) (vsum ds)) ds) =
      ds.length * nsqSum ds - (vsum ds).nsq

def smooth_sound : Prop :=
  ∀ {n : Nat} {d : Nat → Nat → Rat}, Smooth.Metric d → ∀ {tol : Rat}, tol ≤ 1 →
    ∀ {m m' : Smooth.Mat}, Smooth.Bounded n d m → Smooth.smooth n tol m = some m' →
      Smooth.Bounded n d m'

def smooth_none : Prop :=
  ∀ {n : Nat} {d : Nat → Nat → Rat}, Smooth.Metric d → ∀ {tol : Rat}, tol ≤ 1 →
    ∀ {m : Smooth.Mat}, Smooth.Bounded n d m → Smooth.smooth n tol m = none → False

def bond_deriv : Prop :=
  ∀ (r0 kb x : Rat), Nonempty (Deriv.Cert (Mmff.bondE r0 kb) (Mmff.bondD r0 kb x) x)

def vdw_deriv : Prop :=
  ∀ (R eps x : Rat), 0 < R → 0 < x →
    Nonempty (Deriv.Cert (Mmff.vdwE R eps) (Mmff.vdwD R eps x) x)

def ele_const_deriv : Prop :=
  ∀ (q s x : Rat), 0 < x →
    Nonempty (Deriv.Cert (Mmff.eleConstE q s) (Mmff.eleConstD q s x) x)

def ele_dist_deriv : Prop :=
  ∀ (q s x : Rat), 0 < x →
    Nonempty (Deriv.Cert (Mmff.eleDistE q s) (Mmff.eleDistD q s x) x)

def vol_affine : Prop :=
  ∀ (A : M3) (t p1 p2 p3 p4 : V3),
    vol (motion A t p1) (motion A t p2) (motion A t p3) (motion A t p4) =
      A.det * vol p1 p2 p3 p4

def dihedral_dot_motion : Prop :=
  ∀ {A : M3}, A.T.mul A = M3.id → ∀ (t a1 a2 h1 h2 : V3),
    dihedralDot (motion A t a1) (motion A t a2) (motion A t h1) (motion A t h2) =
      dihedralDot a1 a2 h1 h2

end Challenges.Geom
