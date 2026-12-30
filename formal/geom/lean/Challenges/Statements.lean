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

def angle_deriv : Prop :=
  ∀ (k c2 cb ka theta0 x : Rat),
    Nonempty (Deriv.Cert (Angular.angleE k c2 cb ka theta0) (Angular.angleD k c2 cb ka theta0 x) x)

def angle_linear_deriv : Prop :=
  ∀ (c1 ka x : Rat), Nonempty (Deriv.Cert (Angular.linearE c1 ka) (c1 * ka) x)

def stbn_deriv : Prop :=
  ∀ (k c5 theta0 r1 r2 k1 k2 t d1 d2 : Rat),
    Nonempty (Deriv.Cert (fun t => Angular.stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2)
        (Angular.stbnDt k c5 r1 r2 k1 k2 d1 d2) t) ∧
      Nonempty (Deriv.Cert (fun d1 => Angular.stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2)
        (Angular.stbnD1 k c5 theta0 k1 t) d1) ∧
      Nonempty (Deriv.Cert (fun d2 => Angular.stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2)
        (Angular.stbnD2 k c5 theta0 k2 t) d2)

def oop_deriv : Prop :=
  ∀ (k c2 koop x : Rat),
    Nonempty (Deriv.Cert (Angular.oopE k c2 koop) (Angular.oopD k c2 koop x) x)

def torsion_deriv : Prop :=
  ∀ (v1 v2 v3 x : Rat),
    Nonempty (Deriv.Cert (Angular.torsionE v1 v2 v3) (Angular.torsionD v1 v2 v3 x) x)

def torsion_sin_form : Prop :=
  ∀ (v1 v2 v3 c s : Rat), s ≠ 0 → s * s = 1 - c * c →
    -(1 / 2 * (-v1 * s + 2 * v2 * (2 * s * c) - 3 * v3 * (3 * s - 4 * s * (s * s)))) * (1 / s) =
      Angular.torsionD v1 v2 v3 c

def cos_deriv : Prop :=
  ∀ (u v w : Angular.V) (a b c : Rat), a ≠ 0 → b ≠ 0 → a * a = Angular.V.dot u u →
    b * b = Angular.V.dot v v → c * (a * b) = Angular.V.dot u v →
    Nonempty (Deriv.Cert (Angular.cosSq u v w)
      (2 * c * Angular.V.dot (Angular.dcos u v a b c) w) 0)

def torsion_chain : Prop :=
  ∀ (g0 g1 r0 r1 r2 r3 w1 w2 w3 w4 : Angular.V), r2 = Angular.V.smul (-1) r1 →
    Angular.V.dot (Angular.torsionGrad g0 g1 r0 r1 r2 r3).1 w1 +
        Angular.V.dot (Angular.torsionGrad g0 g1 r0 r1 r2 r3).2.1 w2 +
        Angular.V.dot (Angular.torsionGrad g0 g1 r0 r1 r2 r3).2.2.1 w3 +
        Angular.V.dot (Angular.torsionGrad g0 g1 r0 r1 r2 r3).2.2.2 w4 =
      Angular.V.dot g0 (Angular.V.add (Angular.V.cross (Angular.V.sub w1 w2) r1)
          (Angular.V.cross r0 (Angular.V.sub w3 w2))) +
        Angular.V.dot g1 (Angular.V.add (Angular.V.cross (Angular.V.sub w2 w3) r3)
          (Angular.V.cross r2 (Angular.V.sub w4 w3)))

def vol_affine : Prop :=
  ∀ (A : M3) (t p1 p2 p3 p4 : V3),
    vol (motion A t p1) (motion A t p2) (motion A t p3) (motion A t p4) =
      A.det * vol p1 p2 p3 p4

def dihedral_dot_motion : Prop :=
  ∀ {A : M3}, A.T.mul A = M3.id → ∀ (t a1 a2 h1 h2 : V3),
    dihedralDot (motion A t a1) (motion A t a2) (motion A t h1) (motion A t h2) =
      dihedralDot a1 a2 h1 h2

def mem_images : Prop :=
  ∀ {a b : Periodic.Lattice}, Periodic.Recip a b → ∀ {c2 : Rat} {raw : V3}
    {lo hi : Int × Int × Int}, Periodic.Box b c2 raw lo hi → ∀ (n : Int × Int × Int),
    n ∈ Periodic.images a raw c2 lo hi ↔
      V3.nsq (Periodic.cart a (Periodic.shift raw n)) ≤ c2

def image_range : Prop :=
  ∀ {a b : Periodic.Lattice}, Periodic.Recip a b → ∀ {c2 : Rat} {raw : V3}
    {lo hi : Int × Int × Int}, Periodic.Box b c2 raw lo hi → ∀ (n : Int × Int × Int),
    V3.nsq (Periodic.cart a (Periodic.shift raw n)) ≤ c2 → Periodic.Within lo hi n

def min_image_global : Prop :=
  ∀ {a b : Periodic.Lattice}, Periodic.Recip a b → ∀ {c2 : Rat} {raw : V3}
    {lo hi : Int × Int × Int}, Periodic.Box b c2 raw lo hi →
    ∀ (best : Rat) (n0 : Int × Int × Int),
    V3.nsq (Periodic.cart a (Periodic.shift raw n0)) ≤ c2 →
    (∀ n, Periodic.Within lo hi n → best ≤ V3.nsq (Periodic.cart a (Periodic.shift raw n))) →
    ∀ (n : Int × Int × Int), best ≤ V3.nsq (Periodic.cart a (Periodic.shift raw n))

def bins_adjacent : Prop :=
  ∀ {s c x y : Rat} {k l : Int}, 0 < s → c ≤ s → -c ≤ x - y ∧ x - y ≤ c →
    Periodic.InBin s x k → Periodic.InBin s y l → k - 1 ≤ l ∧ l ≤ k + 1

end Challenges.Geom
