import Geom.Mmff

/-!
# MMFF94 angle, stretch-bend, out-of-plane and torsion terms

`crates/chematic-ff/src/rdkit_mmff/angles.rs` and `rdkit_mmff.rs` evaluate
these terms as functions of an angle (or its cosine) and, for stretch-bend,
two bond lengths. This file states each energy and the derivative the gradient
code uses, over `Rat`, and proves them equal to the derivative (`angle_deriv`,
`angle_linear_deriv`, `stbn_deriv`, `oop_deriv`, `torsion_deriv`,
`torsion_sin_form`). It also proves the two steps from a cosine to Cartesian
coordinates: `cos_deriv` (the vector formula behind the derivative of the
cosine between two bond or plane-normal vectors) and `torsion_chain` (the
twelve components `calc_torsion_grad` adds are that derivative through the two
cross products).

Degrees-per-radian factors are parameters, so nothing depends on the value of
π. Not proved: `d(arccos c)/dc = −1/sin θ`, and the Cartesian gradient of the
out-of-plane angle.
-/
namespace Geom.Angular

open Geom.Deriv

/-- Angle bend: `0.5 c2 ka Δ² (1 + cb Δ)` with `Δ = k θ − θ0`
(`k` = degrees per radian). -/
def angleE (k c2 cb ka theta0 t : Rat) : Rat :=
  1 / 2 * c2 * ka * ((k * t - theta0) * (k * t - theta0)) * (1 + cb * (k * t - theta0))

/-- `angle_grad`'s `de_dtheta`. -/
def angleD (k c2 cb ka theta0 t : Rat) : Rat :=
  k * c2 * ka * (k * t - theta0) * (1 + 3 / 2 * cb * (k * t - theta0))

def angleCert (k c2 cb ka theta0 x : Rat) :
    Cert (angleE k c2 cb ka theta0) (angleD k c2 cb ka theta0 x) x :=
  let d := Cert.add (Cert.mul (Cert.const k x) (Cert.id x)) (Cert.const (-theta0) x)
  (Cert.mul (Cert.mul (Cert.const (1 / 2 * c2 * ka) x) (Cert.mul d d))
    (Cert.add (Cert.const 1 x) (Cert.mul (Cert.const cb x) d))).congr
    (by intro y; simp only [angleE]; grind)
    (by simp only [angleD]; grind)

theorem angle_deriv (k c2 cb ka theta0 x : Rat) :
    Nonempty (Cert (angleE k c2 cb ka theta0) (angleD k c2 cb ka theta0 x) x) :=
  ⟨angleCert k c2 cb ka theta0 x⟩

/-- A linear angle, as a function of the cosine: `c1 ka (1 + c)`. -/
def linearE (c1 ka c : Rat) : Rat := c1 * ka * (1 + c)

def linearCert (c1 ka x : Rat) : Cert (linearE c1 ka) (c1 * ka) x :=
  (Cert.mul (Cert.const (c1 * ka) x) (Cert.add (Cert.const 1 x) (Cert.id x))).congr
    (by intro y; simp only [linearE]) (by grind)

theorem angle_linear_deriv (c1 ka x : Rat) : Nonempty (Cert (linearE c1 ka) (c1 * ka) x) :=
  ⟨linearCert c1 ka x⟩

/-- Stretch-bend: `c5 (k θ − θ0) (k1 (d1 − r1) + k2 (d2 − r2))`. -/
def stbnE (k c5 theta0 r1 r2 k1 k2 t d1 d2 : Rat) : Rat :=
  c5 * (k * t - theta0) * k1 * (d1 - r1) + c5 * (k * t - theta0) * k2 * (d2 - r2)

/-- The coefficient of `∇θ` in `stbn_grad` (`c5 · dist_term`). -/
def stbnDt (k c5 r1 r2 k1 k2 d1 d2 : Rat) : Rat := c5 * (k * (k1 * (d1 - r1) + k2 * (d2 - r2)))
/-- The coefficient of `∇d1` (`c5 · fc1 · angle_term`). -/
def stbnD1 (k c5 theta0 k1 t : Rat) : Rat := c5 * (k1 * (k * t - theta0))
/-- The coefficient of `∇d2`. -/
def stbnD2 (k c5 theta0 k2 t : Rat) : Rat := c5 * (k2 * (k * t - theta0))

def stbnTCert (k c5 theta0 r1 r2 k1 k2 d1 d2 x : Rat) :
    Cert (fun t => stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2) (stbnDt k c5 r1 r2 k1 k2 d1 d2) x :=
  let d := Cert.add (Cert.mul (Cert.const k x) (Cert.id x)) (Cert.const (-theta0) x)
  (Cert.mul (Cert.const (c5 * (k1 * (d1 - r1) + k2 * (d2 - r2))) x) d).congr
    (by intro y; simp only [stbnE]; grind)
    (by simp only [stbnDt]; grind)

def stbnD1Cert (k c5 theta0 r1 r2 k1 k2 t d2 x : Rat) :
    Cert (fun d1 => stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2) (stbnD1 k c5 theta0 k1 t) x :=
  (Cert.add (Cert.mul (Cert.const (c5 * (k * t - theta0) * k1) x)
      (Cert.add (Cert.id x) (Cert.const (-r1) x)))
    (Cert.const (c5 * (k * t - theta0) * k2 * (d2 - r2)) x)).congr
    (by intro y; simp only [stbnE]; grind)
    (by simp only [stbnD1]; grind)

def stbnD2Cert (k c5 theta0 r1 r2 k1 k2 t d1 x : Rat) :
    Cert (fun d2 => stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2) (stbnD2 k c5 theta0 k2 t) x :=
  (Cert.add (Cert.const (c5 * (k * t - theta0) * k1 * (d1 - r1)) x)
    (Cert.mul (Cert.const (c5 * (k * t - theta0) * k2) x)
      (Cert.add (Cert.id x) (Cert.const (-r2) x)))).congr
    (by intro y; simp only [stbnE]; grind)
    (by simp only [stbnD2]; grind)

theorem stbn_deriv (k c5 theta0 r1 r2 k1 k2 t d1 d2 : Rat) :
    Nonempty (Cert (fun t => stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2)
        (stbnDt k c5 r1 r2 k1 k2 d1 d2) t) ∧
      Nonempty (Cert (fun d1 => stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2)
        (stbnD1 k c5 theta0 k1 t) d1) ∧
      Nonempty (Cert (fun d2 => stbnE k c5 theta0 r1 r2 k1 k2 t d1 d2)
        (stbnD2 k c5 theta0 k2 t) d2) :=
  ⟨⟨stbnTCert k c5 theta0 r1 r2 k1 k2 d1 d2 t⟩, ⟨stbnD1Cert k c5 theta0 r1 r2 k1 k2 t d2 d1⟩,
    ⟨stbnD2Cert k c5 theta0 r1 r2 k1 k2 t d1 d2⟩⟩

/-- Out-of-plane bend: `0.5 c2 koop (k χ)²`. -/
def oopE (k c2 koop t : Rat) : Rat := 1 / 2 * c2 * koop * (k * t) * (k * t)
/-- `oop_grad`'s `de_dchi`. -/
def oopD (k c2 koop t : Rat) : Rat := k * c2 * koop * (k * t)

def oopCert (k c2 koop x : Rat) : Cert (oopE k c2 koop) (oopD k c2 koop x) x :=
  let d := Cert.mul (Cert.const k x) (Cert.id x)
  (Cert.mul (Cert.mul (Cert.const (1 / 2 * c2 * koop) x) d) d).congr
    (by intro y; simp only [oopE])
    (by simp only [oopD]; grind)

theorem oop_deriv (k c2 koop x : Rat) :
    Nonempty (Cert (oopE k c2 koop) (oopD k c2 koop x) x) := ⟨oopCert k c2 koop x⟩

/-- `torsion_energy` as a function of `c = cos φ`, with `cos2 = 2c² − 1` and
`cos3 = c (2 cos2 − 1)` as the code writes them. -/
def torsionE (v1 v2 v3 c : Rat) : Rat :=
  1 / 2 * (v1 * (1 + c) + v2 * (1 - (2 * c * c - 1)) + v3 * (1 + c * (2 * (2 * c * c - 1) - 1)))

/-- The `sin_term` of `torsion_grad` with consistent torsions. -/
def torsionD (v1 v2 v3 c : Rat) : Rat :=
  1 / 2 * (v1 - 4 * v2 * c + v3 * (12 * c * c - 3))

def torsionCert (v1 v2 v3 x : Rat) : Cert (torsionE v1 v2 v3) (torsionD v1 v2 v3 x) x :=
  let c := Cert.id x
  let cos2 := Cert.add (Cert.mul (Cert.mul (Cert.const 2 x) c) c) (Cert.const (-1) x)
  let cos3 := Cert.mul c (Cert.add (Cert.mul (Cert.const 2 x) cos2) (Cert.const (-1) x))
  (Cert.mul (Cert.const (1 / 2) x)
    (Cert.add (Cert.add
      (Cert.mul (Cert.const v1 x) (Cert.add (Cert.const 1 x) c))
      (Cert.mul (Cert.const v2 x) (Cert.add (Cert.const 1 x) (Cert.mul (Cert.const (-1) x) cos2))))
      (Cert.mul (Cert.const v3 x) (Cert.add (Cert.const 1 x) cos3)))).congr
    (by intro y; simp only [torsionE]; grind)
    (by simp only [torsionD]; grind)

theorem torsion_deriv (v1 v2 v3 x : Rat) :
    Nonempty (Cert (torsionE v1 v2 v3) (torsionD v1 v2 v3 x) x) := ⟨torsionCert v1 v2 v3 x⟩

/-- The default (RDKit) `sin_term`, `−dE/dφ / sin φ` written with `sin 2φ` and
`sin 3φ`, is `dE/dc` wherever `sin φ ≠ 0`. -/
theorem torsion_sin_form (v1 v2 v3 c s : Rat) (hs : s ≠ 0) (h : s * s = 1 - c * c) :
    -(1 / 2 * (-v1 * s + 2 * v2 * (2 * s * c) - 3 * v3 * (3 * s - 4 * s * (s * s)))) * (1 / s) =
      torsionD v1 v2 v3 c := by
  have e : -(1 / 2 * (-v1 * s + 2 * v2 * (2 * s * c) - 3 * v3 * (3 * s - 4 * s * (s * s)))) =
      torsionD v1 v2 v3 c * s := by
    rw [h]; simp only [torsionD]; grind
  rw [e]
  grind

structure V where
  x : Rat
  y : Rat
  z : Rat

def V.add (u v : V) : V := ⟨u.x + v.x, u.y + v.y, u.z + v.z⟩
def V.sub (u v : V) : V := ⟨u.x - v.x, u.y - v.y, u.z - v.z⟩
def V.smul (k : Rat) (u : V) : V := ⟨k * u.x, k * u.y, k * u.z⟩
def V.dot (u v : V) : Rat := u.x * v.x + u.y * v.y + u.z * v.z
def V.cross (u v : V) : V :=
  ⟨u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x⟩

/-- The derivative of the cosine of `(u, v)` by `u`, with `a = |u|`, `b = |v|`
and `c` the cosine. -/
def dcos (u v : V) (a b c : Rat) : V :=
  V.smul (1 / a) (V.sub (V.smul (1 / b) v) (V.smul (c / a) u))

/-- `cos²` of the angle between `u + h w` and `v`, a rational function of `h`. -/
def cosSq (u v w : V) (h : Rat) : Rat :=
  V.dot (V.add u (V.smul h w)) v * V.dot (V.add u (V.smul h w)) v *
    (1 / (V.dot (V.add u (V.smul h w)) (V.add u (V.smul h w)) * V.dot v v))

/-- With `a² = u·u`, `b² = v·v` and `c = u·v / (a b)`, moving `u` along `w`
changes `cos²` at the rate `2 c (dcos u v · w)`: `dcos` is the gradient of the
cosine (`dcos` in `AngleAtoms::for_gradient` and `calc_torsion_grad`). -/
def cosCert (u v w : V) (a b c : Rat) (ha : a ≠ 0) (hb : b ≠ 0) (haa : a * a = V.dot u u)
    (hbb : b * b = V.dot v v) (hc : c * (a * b) = V.dot u v) :
    Cert (cosSq u v w) (2 * c * V.dot (dcos u v a b c) w) 0 :=
  have h0 : V.dot (V.add u (V.smul 0 w)) (V.add u (V.smul 0 w)) * V.dot v v ≠ 0 := by
    have e : V.dot (V.add u (V.smul 0 w)) (V.add u (V.smul 0 w)) = a * a := by
      rw [haa]; simp only [V.dot, V.add, V.smul]; grind
    rw [e, ← hbb]
    intro z
    rcases Rat.mul_eq_zero.mp z with z | z <;> rcases Rat.mul_eq_zero.mp z with z | z
    · exact ha z
    · exact ha z
    · exact hb z
    · exact hb z
  let t := Cert.id 0
  let num := Cert.add (Cert.const (V.dot u v) 0) (Cert.mul t (Cert.const (V.dot w v) 0))
  let den := Cert.mul
    (Cert.add (Cert.const (V.dot u u) 0)
      (Cert.add (Cert.mul t (Cert.const (2 * V.dot u w) 0))
        (Cert.mul (Cert.mul t t) (Cert.const (V.dot w w) 0))))
    (Cert.const (V.dot v v) 0)
  (Cert.mul (Cert.mul num num) (Cert.inv den (by
      have e : V.dot u u + (0 * (2 * V.dot u w) + 0 * 0 * V.dot w w) = V.dot u u := by grind
      show (V.dot u u + (0 * (2 * V.dot u w) + 0 * 0 * V.dot w w)) * V.dot v v ≠ 0
      rw [e, ← haa, ← hbb]
      intro z
      rcases Rat.mul_eq_zero.mp z with z | z <;> rcases Rat.mul_eq_zero.mp z with z | z
      · exact ha z
      · exact ha z
      · exact hb z
      · exact hb z))).congr
    (by
      intro y
      have e1 : V.dot (V.add u (V.smul y w)) v = V.dot u v + y * V.dot w v := by
        simp only [V.dot, V.add, V.smul]; grind
      have e2 : V.dot (V.add u (V.smul y w)) (V.add u (V.smul y w)) =
          V.dot u u + (y * (2 * V.dot u w) + y * y * V.dot w w) := by
        simp only [V.dot, V.add, V.smul]; grind
      simp only [cosSq, e1, e2])
    (by
      have e : V.dot (dcos u v a b c) w = 1 / a * (1 / b * V.dot w v - c / a * V.dot u w) := by
        simp only [dcos, V.dot, V.sub, V.smul]; grind
      rw [e, ← haa, ← hbb, ← hc]
      grind)

theorem cos_deriv (u v w : V) (a b c : Rat) (ha : a ≠ 0) (hb : b ≠ 0) (haa : a * a = V.dot u u)
    (hbb : b * b = V.dot v v) (hc : c * (a * b) = V.dot u v) :
    Nonempty (Cert (cosSq u v w) (2 * c * V.dot (dcos u v a b c) w) 0) :=
  ⟨cosCert u v w a b c ha hb haa hbb hc⟩

/-- `calc_torsion_grad`'s twelve components, per atom, from `g0 = dcos/dt0`,
`g1 = dcos/dt1` and the bond vectors `r0 = p1 − p2`, `r1 = p3 − p2`,
`r2 = p2 − p3`, `r3 = p4 − p3`. -/
def torsionGrad (g0 g1 r0 r1 r2 r3 : V) : V × V × V × V :=
  (⟨g0.z * r1.y - g0.y * r1.z, g0.x * r1.z - g0.z * r1.x, g0.y * r1.x - g0.x * r1.y⟩,
   ⟨g0.y * (r1.z - r0.z) + g0.z * (r0.y - r1.y) + g1.y * (-r3.z) + g1.z * r3.y,
    g0.x * (r0.z - r1.z) + g0.z * (r1.x - r0.x) + g1.x * r3.z + g1.z * (-r3.x),
    g0.x * (r1.y - r0.y) + g0.y * (r0.x - r1.x) + g1.x * (-r3.y) + g1.y * r3.x⟩,
   ⟨g0.y * r0.z + g0.z * (-r0.y) + g1.y * (r3.z - r2.z) + g1.z * (r2.y - r3.y),
    g0.x * (-r0.z) + g0.z * r0.x + g1.x * (r2.z - r3.z) + g1.z * (r3.x - r2.x),
    g0.x * r0.y + g0.y * (-r0.x) + g1.x * (r3.y - r2.y) + g1.y * (r2.x - r3.x)⟩,
   ⟨g1.y * r2.z - g1.z * r2.y, g1.z * r2.x - g1.x * r2.z, g1.x * r2.y - g1.y * r2.x⟩)

/-- Moving the atoms along `w1 … w4` moves `t0 = r0 × r1` and `t1 = r2 × r3` at
the rates below; the components are that change seen through `g0` and `g1`. -/
theorem torsion_chain (g0 g1 r0 r1 r2 r3 w1 w2 w3 w4 : V) (hr : r2 = V.smul (-1) r1) :
    let g := torsionGrad g0 g1 r0 r1 r2 r3
    V.dot g.1 w1 + V.dot g.2.1 w2 + V.dot g.2.2.1 w3 + V.dot g.2.2.2 w4 =
      V.dot g0 (V.add (V.cross (V.sub w1 w2) r1) (V.cross r0 (V.sub w3 w2))) +
        V.dot g1 (V.add (V.cross (V.sub w2 w3) r3) (V.cross r2 (V.sub w4 w3))) := by
  subst hr
  simp only [torsionGrad, V.dot, V.add, V.sub, V.cross, V.smul]
  grind

end Geom.Angular
