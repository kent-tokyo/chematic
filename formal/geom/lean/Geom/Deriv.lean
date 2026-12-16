/-!
# Derivatives of rational functions, by certificate

Lean core has no real analysis, but every MMFF pair term is a rational
function of the distance `r`. For a rational function `f`, the number `f'`
is its derivative at `x` exactly when

    D(h) · (f(x + h) − f(x) − h · f') = h² · N(h)

for polynomials `N`, `D` in `h` with `D(0) ≠ 0` (then the remainder is
`h² · N(h)/D(h)`, a rational function continuous at `h = 0`, so it is
`O(h²)`). `Cert f f' x` packages such `N`, `D`; polynomials are expression
trees `P` (constants, `h`, `+`, `·`), so they are polynomials by
construction.

The rules `Cert.const`, `Cert.id`, `Cert.add`, `Cert.mul`, `Cert.inv`
(quotient rule for `1/g` with `g(x) ≠ 0`) and `Cert.congr` build
certificates for every term in `Geom.Mmff`.
-/
namespace Geom.Deriv

/-- Polynomials in `h`, as expressions. -/
inductive P where
  | c (r : Rat)
  | h
  | add (p q : P)
  | mul (p q : P)

def P.ev : P → Rat → Rat
  | .c r, _ => r
  | .h, t => t
  | .add p q, t => p.ev t + q.ev t
  | .mul p q, t => p.ev t * q.ev t

/-- `p(k·h)`. -/
def P.sc (k : Rat) : P → P
  | .c r => .c r
  | .h => .mul (.c k) .h
  | .add p q => .add (p.sc k) (q.sc k)
  | .mul p q => .mul (p.sc k) (q.sc k)

theorem P.ev_sc (k t : Rat) : ∀ p : P, (p.sc k).ev t = p.ev (k * t)
  | .c _ => rfl
  | .h => rfl
  | .add p q => by simp only [P.sc, P.ev, P.ev_sc k t p, P.ev_sc k t q]
  | .mul p q => by simp only [P.sc, P.ev, P.ev_sc k t p, P.ev_sc k t q]

structure Cert (f : Rat → Rat) (f' : Rat) (x : Rat) where
  N : P
  D : P
  hD : D.ev 0 ≠ 0
  eq : ∀ h, D.ev h ≠ 0 → D.ev h * (f (x + h) - f x - h * f') = h * h * N.ev h

namespace Cert

def const (k x : Rat) : Cert (fun _ => k) 0 x where
  N := .c 0
  D := .c 1
  hD := by decide
  eq := by intro h _; simp only [P.ev]; grind

def id (x : Rat) : Cert (fun y => y) 1 x where
  N := .c 0
  D := .c 1
  hD := by decide
  eq := by intro h _; simp only [P.ev]; grind

theorem ne_of_mul_ne {a b : Rat} (h : a * b ≠ 0) : a ≠ 0 ∧ b ≠ 0 :=
  ⟨fun e => h (by rw [e, Rat.zero_mul]), fun e => h (by rw [e, Rat.mul_zero])⟩

def add {f g : Rat → Rat} {f' g' x : Rat} (cf : Cert f f' x) (cg : Cert g g' x) :
    Cert (fun y => f y + g y) (f' + g') x where
  N := .add (.mul cf.N cg.D) (.mul cg.N cf.D)
  D := .mul cf.D cg.D
  hD := by
    simp only [P.ev]
    intro e
    rcases Rat.mul_eq_zero.mp e with e | e
    · exact cf.hD e
    · exact cg.hD e
  eq := by
    intro h hD
    simp only [P.ev] at hD ⊢
    have ⟨h1, h2⟩ := ne_of_mul_ne hD
    have e1 := cf.eq h h1
    have e2 := cg.eq h h2
    grind

def mul {f g : Rat → Rat} {f' g' x : Rat} (cf : Cert f f' x) (cg : Cert g g' x) :
    Cert (fun y => f y * g y) (f' * g x + f x * g') x where
  N := .add (.add (.mul (.c (f x)) (.mul cg.N cf.D)) (.mul (.c (g x)) (.mul cf.N cg.D)))
    (.mul (.add (.mul (.c f') cf.D) (.mul .h cf.N)) (.add (.mul (.c g') cg.D) (.mul .h cg.N)))
  D := .mul cf.D cg.D
  hD := by
    simp only [P.ev]
    intro e
    rcases Rat.mul_eq_zero.mp e with e | e
    · exact cf.hD e
    · exact cg.hD e
  eq := by
    intro h hD
    simp only [P.ev] at hD ⊢
    have ⟨h1, h2⟩ := ne_of_mul_ne hD
    have e1 := cf.eq h h1
    have e2 := cg.eq h h2
    grind

/-- Quotient rule for `1 / g`. -/
def inv {g : Rat → Rat} {g' x : Rat} (cg : Cert g g' x) (hg : g x ≠ 0) :
    Cert (fun y => 1 / g y) (-(g' / (g x * g x))) x where
  N := .mul cg.D
    (.add (.add (.mul (.c (-(g x))) cg.N) (.mul (.c (g' * g')) cg.D)) (.mul (.mul .h (.c g')) cg.N))
  D := .mul (.mul (.c (g x * g x)) cg.D)
    (.add (.add (.mul (.c (g x)) cg.D) (.mul (.mul .h (.c g')) cg.D)) (.mul (.mul .h .h) cg.N))
  hD := by
    simp only [P.ev]
    have := cg.hD
    intro e
    have : g x * g x * cg.D.ev 0 * (g x * cg.D.ev 0) ≠ 0 := by
      intro z
      rcases Rat.mul_eq_zero.mp z with z | z
      · rcases Rat.mul_eq_zero.mp z with z | z
        · rcases Rat.mul_eq_zero.mp z with z | z <;> exact hg z
        · exact cg.hD z
      · rcases Rat.mul_eq_zero.mp z with z | z
        · exact hg z
        · exact cg.hD z
    apply this
    grind
  eq := by
    intro h hD
    simp only [P.ev] at hD ⊢
    have ⟨hA, hK⟩ := ne_of_mul_ne hD
    have ⟨_, hDh⟩ := ne_of_mul_ne hA
    have e1 := cg.eq h hDh
    have hG : cg.D.ev h * g (x + h) =
        g x * cg.D.ev h + h * g' * cg.D.ev h + h * h * cg.N.ev h := by grind
    have hGne : cg.D.ev h * g (x + h) ≠ 0 := by rw [hG]; exact hK
    have ⟨_, hgh⟩ := ne_of_mul_ne hGne
    have hgx := hg
    grind

/-- Rescaling the argument: from `f` at `x / R` to `y ↦ f (y / R)` at `x`. -/
def scale {f : Rat → Rat} {f' x R : Rat} (hR : R ≠ 0) (cf : Cert f f' (x / R)) :
    Cert (fun y => f (y / R)) (f' / R) x where
  N := .mul (.c (1 / (R * R))) (cf.N.sc (1 / R))
  D := cf.D.sc (1 / R)
  hD := by rw [P.ev_sc, Rat.mul_zero]; exact cf.hD
  eq := by
    intro h hh
    simp only [P.ev, P.ev_sc] at hh ⊢
    have e := cf.eq (1 / R * h) hh
    have hx : (x + h) / R = x / R + 1 / R * h := by grind
    rw [hx]
    grind

def congr {f g : Rat → Rat} {f' g' x : Rat} (c : Cert f f' x) (hf : ∀ y, f y = g y)
    (hd : f' = g') : Cert g g' x where
  N := c.N
  D := c.D
  hD := c.hD
  eq := by intro h hh; rw [← hf, ← hf, ← hd]; exact c.eq h hh

end Cert

end Geom.Deriv
