import Geom.Deriv

/-!
# MMFF94 pair terms: the analytic gradient is the derivative of the energy

`crates/chematic-ff/src/rdkit_mmff.rs` evaluates each bond-stretch, van der
Waals and electrostatic term as a function of one interatomic distance `r`
(`bond_energy`, `vdw_energy`, `nonbonded_energy`), and its gradient code
(`bond_grad`, `nonbonded_grad`) writes a separate closed form `dE/dr`. This
file states both exactly as the Rust code writes them, over `Rat` with the
decimal constants as exact fractions, and proves for every `r > 0` (and
`R* > 0` for van der Waals) that the closed form is the derivative of the
energy at `r` (`bond_deriv`, `vdw_deriv`, `ele_const_deriv`,
`ele_dist_deriv`), by building a `Cert` from the rules in `Geom.Deriv`.

What is proved is real arithmetic on exact rationals. The floating-point
implementation is checked against these formulas by `geom-check mmff`,
within a stated tolerance, and the chain-rule factor `(p_i − p_j)/r` that
turns `dE/dr` into a Cartesian gradient is the textbook one, applied by the
checker, not proved here. Angle, stretch-bend, out-of-plane and torsion
terms are not covered.
-/
namespace Geom.Mmff

open Geom.Deriv

/-- `MDYNE_A_TO_KCAL_MOL`. -/
def c1 : Rat := 1439325 / 10000
/-- Electrostatic constant `332.0716`. -/
def kel : Rat := 3320716 / 10000

def bondE (r0 kb r : Rat) : Rat :=
  1 / 2 * c1 * kb * ((r - r0) * (r - r0)) *
    (1 + -2 * (r - r0) + 7 / 12 * -2 * -2 * ((r - r0) * (r - r0)))

/-- `bond_grad`'s `de_dr`. -/
def bondD (r0 kb r : Rat) : Rat :=
  c1 * kb * (r - r0) *
    (1 + 3 / 2 * -2 * (r - r0) + 2 * (7 / 12) * -2 * -2 * (r - r0) * (r - r0))

def bondCert (r0 kb x : Rat) : Cert (bondE r0 kb) (bondD r0 kb x) x :=
  let d := Cert.add (Cert.id x) (Cert.const (-r0) x)
  let dd := Cert.mul d d
  let c := Cert.add (Cert.add (Cert.const 1 x) (Cert.mul (Cert.const (-2) x) d))
    (Cert.mul (Cert.const (7 / 12 * -2 * -2) x) dd)
  (Cert.mul (Cert.mul (Cert.const (1 / 2 * c1 * kb) x) dd) c).congr
    (by intro y; simp only [bondE]; grind)
    (by simp only [bondD]; grind)

theorem bond_deriv (r0 kb x : Rat) :
    Nonempty (Cert (bondE r0 kb) (bondD r0 kb x) x) := ⟨bondCert r0 kb x⟩

/-- `vdw_energy` (buffered 14-7). -/
def vdwE (R eps r : Rat) : Rat :=
  eps * (107 / 100 * R / (r + 7 / 100 * R)) ^ 7 *
    (112 / 100 * R ^ 7 / (r ^ 7 + 12 / 100 * R ^ 7) - 2)

/-- `nonbonded_grad`'s van der Waals `de_dr` (before the division by `dist`). -/
def vdwD (R eps r : Rat) : Rat :=
  eps / R * (107 / 100 / (r / R + 7 / 100)) ^ 7 *
    (-(112 / 100 * 7) * (r / R) ^ 6 / ((r / R) ^ 7 + 12 / 100) ^ 2 +
      (-(112 / 100 * 7) / ((r / R) ^ 7 + 12 / 100) + 14) / (r / R + 7 / 100))

/-- `f ^ (n + 1)` from `f`. -/
def certPow {f : Rat → Rat} {f' x : Rat} (cf : Cert f f' x) :
    (n : Nat) → Cert (fun y => f y ^ (n + 1)) ((n + 1 : Rat) * f x ^ n * f') x
  | 0 => cf.congr (by intro y; grind) (by grind)
  | n + 1 => (Cert.mul (certPow cf n) cf).congr (by intro y; grind) (by push_cast; grind)

theorem pos_ne {a : Rat} (h : 0 < a) : a ≠ 0 := fun e => by rw [e] at h; exact Rat.lt_irrefl h

theorem pow_pos' {a : Rat} (h : 0 < a) : ∀ n : Nat, 0 < a ^ n
  | 0 => by rw [Rat.pow_zero]; decide
  | n + 1 => by rw [Rat.pow_succ]; exact Rat.mul_pos (pow_pos' h n) h

theorem div_pow' (a b : Rat) : ∀ n : Nat, (a / b) ^ n = a ^ n / b ^ n
  | 0 => by simp [Rat.pow_zero]; grind
  | n + 1 => by rw [Rat.pow_succ, Rat.pow_succ, Rat.pow_succ, div_pow' a b n]; grind

theorem mul_div_mul' (a c R : Rat) (hR : R ≠ 0) : a * R / (c * R) = a / c := by
  by_cases hc : c = 0
  · subst hc; simp [Rat.div_def]
  · grind

/-- The van der Waals term in the reduced distance `q = r / R*`, as
`nonbonded_grad` writes it. -/
def vdwQ (eps q : Rat) : Rat :=
  eps * (107 / 100 * (1 / (q + 7 / 100))) ^ 7 * (112 / 100 * (1 / (q ^ 7 + 12 / 100)) + -2)

def vdwQD (eps q : Rat) : Rat :=
  eps * (107 / 100 / (q + 7 / 100)) ^ 7 *
    (-(112 / 100 * 7) * q ^ 6 / (q ^ 7 + 12 / 100) ^ 2 +
      (-(112 / 100 * 7) / (q ^ 7 + 12 / 100) + 14) / (q + 7 / 100))

def vdwQCert (eps q : Rat) (hq : 0 < q) : Cert (vdwQ eps) (vdwQD eps q) q :=
  have hA : 0 < q + 7 / 100 := by grind
  have hB : 0 < q ^ 7 + 12 / 100 := by have := pow_pos' hq 7; grind
  let a := Cert.mul (Cert.const (107 / 100) q)
    (Cert.inv (Cert.add (Cert.id q) (Cert.const (7 / 100) q)) (pos_ne hA))
  let b := Cert.add (Cert.mul (Cert.const (112 / 100) q)
      (Cert.inv (Cert.add (certPow (Cert.id q) 6) (Cert.const (12 / 100) q)) (pos_ne hB)))
    (Cert.const (-2) q)
  (Cert.mul (Cert.mul (Cert.const eps q) (certPow a 6)) b).congr
    (by intro y; simp only [vdwQ])
    (by
      have hAn := pos_ne hA
      have hBn := pos_ne hB
      have hAA := pos_ne (Rat.mul_pos hA hA)
      have hBB := pos_ne (Rat.mul_pos hB hB)
      have hB2 := pos_ne (pow_pos' hB 2)
      simp only [vdwQD]
      grind)

def vdwCert (R eps x : Rat) (hR : 0 < R) (hx : 0 < x) : Cert (vdwE R eps) (vdwD R eps x) x :=
  have hq : 0 < x / R := by rw [Rat.div_def]; exact Rat.mul_pos hx (Rat.inv_pos.mpr hR)
  (Cert.scale (pos_ne hR) (vdwQCert eps (x / R) hq)).congr
    (by
      intro y
      have hRn := pos_ne hR
      have hR7 := pos_ne (pow_pos' hR 7)
      have e1 : y + 7 / 100 * R = (y / R + 7 / 100) * R := by grind
      have e2 : y ^ 7 + 12 / 100 * R ^ 7 = ((y / R) ^ 7 + 12 / 100) * R ^ 7 := by
        rw [div_pow']; grind
      simp only [vdwQ, vdwE]
      rw [e1, e2, mul_div_mul' _ _ _ hRn, mul_div_mul' _ _ _ hR7]
      grind)
    (by have := pos_ne hR; simp only [vdwQD, vdwD]; grind)

theorem vdw_deriv (R eps x : Rat) (hR : 0 < R) (hx : 0 < x) :
    Nonempty (Cert (vdwE R eps) (vdwD R eps x) x) := ⟨vdwCert R eps x hR hx⟩

/-- Electrostatics, constant dielectric: `332.0716 q / (r + 0.05) · s`
(`s = 0.75` for 1-4 pairs). -/
def eleConstE (q s r : Rat) : Rat := kel * q / (r + 5 / 100) * s
def eleConstD (q s r : Rat) : Rat := -kel * 1 * q / ((r + 5 / 100) * (r + 5 / 100)) * s

/-- Electrostatics, distance-dependent dielectric: `332.0716 q / (r + 0.05)² · s`. -/
def eleDistE (q s r : Rat) : Rat := kel * q / ((r + 5 / 100) * (r + 5 / 100)) * s
def eleDistD (q s r : Rat) : Rat :=
  -kel * 2 * q / ((r + 5 / 100) * ((r + 5 / 100) * (r + 5 / 100))) * s

def eleConstCert (q s x : Rat) (hx : 0 < x) : Cert (eleConstE q s) (eleConstD q s x) x :=
  have hA : 0 < x + 5 / 100 := by grind
  (Cert.mul (Cert.const (kel * q * s) x)
    (Cert.inv (Cert.add (Cert.id x) (Cert.const (5 / 100) x)) (pos_ne hA))).congr
    (by intro y; simp only [eleConstE]; grind)
    (by have := pos_ne hA; simp only [eleConstD]; grind)

def eleDistCert (q s x : Rat) (hx : 0 < x) : Cert (eleDistE q s) (eleDistD q s x) x :=
  have hA : 0 < x + 5 / 100 := by grind
  let d := Cert.add (Cert.id x) (Cert.const (5 / 100) x)
  (Cert.mul (Cert.const (kel * q * s) x)
    (Cert.inv (Cert.mul d d) (pos_ne (Rat.mul_pos hA hA)))).congr
    (by intro y; simp only [eleDistE]; grind)
    (by have := pos_ne hA; simp only [eleDistD]; grind)

theorem ele_const_deriv (q s x : Rat) (hx : 0 < x) :
    Nonempty (Cert (eleConstE q s) (eleConstD q s x) x) := ⟨eleConstCert q s x hx⟩

theorem ele_dist_deriv (q s x : Rat) (hx : 0 < x) :
    Nonempty (Cert (eleDistE q s) (eleDistD q s x) x) := ⟨eleDistCert q s x hx⟩

end Geom.Mmff
