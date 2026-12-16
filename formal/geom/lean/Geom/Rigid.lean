/-!
# Rigid motions and best-fit superposition (exact rational model)

Points are triples of rationals, rotations 3×3 rational matrices `R` with
`Rᵀ R = I`, `R Rᵀ = I` and `det R = 1` (`Rot`). A rigid motion is
`v ↦ R v + t`. Nothing here uses real numbers or square roots: RMSD is
`sqrt (SSD / n)`, so statements are about the sum of squared deviations
`ssd`, which determines it.

* `nsq_app` / `dist_motion`: a rotation keeps lengths; a rigid motion
  keeps distances.
* `ssd_motion`: moving both point sets by the same motion keeps their SSD.
* `fits_invariant`: the set of SSD values reachable by superposing `xs` onto
  `ys` with some proper rigid motion (what Kabsch minimises) is the same
  after moving `xs` by one proper motion and `ys` by another. So the
  optimal RMSD of a superposition does not depend on the input poses.
* `translate_bound` / `translate_attained`: for a fixed rotation the best
  translation is the centroid difference, and it attains
  `n Σ |dᵢ|² − |Σ dᵢ|²` (times `1/n`).
-/
namespace Geom

structure V3 where
  x : Rat
  y : Rat
  z : Rat
deriving Inhabited

structure M3 where
  a : Rat
  b : Rat
  c : Rat
  d : Rat
  e : Rat
  f : Rat
  g : Rat
  h : Rat
  i : Rat
deriving Inhabited

namespace V3
def add (u v : V3) : V3 := ⟨u.x + v.x, u.y + v.y, u.z + v.z⟩
def sub (u v : V3) : V3 := ⟨u.x - v.x, u.y - v.y, u.z - v.z⟩
def smul (k : Rat) (v : V3) : V3 := ⟨k * v.x, k * v.y, k * v.z⟩
def dot (u v : V3) : Rat := u.x * v.x + u.y * v.y + u.z * v.z
def nsq (v : V3) : Rat := dot v v
def zero : V3 := ⟨0, 0, 0⟩
end V3

namespace M3
def id : M3 := ⟨1, 0, 0, 0, 1, 0, 0, 0, 1⟩
def T (P : M3) : M3 := ⟨P.a, P.d, P.g, P.b, P.e, P.h, P.c, P.f, P.i⟩
def mul (P Q : M3) : M3 :=
  ⟨P.a*Q.a + P.b*Q.d + P.c*Q.g, P.a*Q.b + P.b*Q.e + P.c*Q.h, P.a*Q.c + P.b*Q.f + P.c*Q.i,
   P.d*Q.a + P.e*Q.d + P.f*Q.g, P.d*Q.b + P.e*Q.e + P.f*Q.h, P.d*Q.c + P.e*Q.f + P.f*Q.i,
   P.g*Q.a + P.h*Q.d + P.i*Q.g, P.g*Q.b + P.h*Q.e + P.i*Q.h, P.g*Q.c + P.h*Q.f + P.i*Q.i⟩
def app (P : M3) (v : V3) : V3 :=
  ⟨P.a*v.x + P.b*v.y + P.c*v.z, P.d*v.x + P.e*v.y + P.f*v.z, P.g*v.x + P.h*v.y + P.i*v.z⟩
def det (P : M3) : Rat :=
  P.a*(P.e*P.i - P.f*P.h) - P.b*(P.d*P.i - P.f*P.g) + P.c*(P.d*P.h - P.e*P.g)
end M3

/-- Proper rotation. -/
def Rot (R : M3) : Prop := R.T.mul R = M3.id ∧ R.mul R.T = M3.id ∧ R.det = 1

/-- The rigid motion `v ↦ R v + t`. -/
def motion (R : M3) (t : V3) (v : V3) : V3 := (R.app v).add t

theorem mul_assoc' (P Q R : M3) : (P.mul Q).mul R = P.mul (Q.mul R) := by
  cases P; cases Q; cases R; simp only [M3.mul, M3.mk.injEq]; grind

theorem T_mul (P Q : M3) : (P.mul Q).T = Q.T.mul P.T := by
  cases P; cases Q; simp only [M3.mul, M3.T, M3.mk.injEq]; grind

theorem T_T (P : M3) : P.T.T = P := by cases P; rfl

theorem mul_id (P : M3) : P.mul M3.id = P := by
  cases P; simp only [M3.mul, M3.id, M3.mk.injEq]; grind

theorem id_mul (P : M3) : M3.id.mul P = P := by
  cases P; simp only [M3.mul, M3.id, M3.mk.injEq]; grind

theorem det_mul (P Q : M3) : (P.mul Q).det = P.det * Q.det := by
  cases P; cases Q; simp only [M3.mul, M3.det]; grind

theorem det_T (P : M3) : P.T.det = P.det := by
  cases P; simp only [M3.T, M3.det]; grind

theorem app_mul (P Q : M3) (v : V3) : (P.mul Q).app v = P.app (Q.app v) := by
  cases P; cases Q; cases v; simp only [M3.mul, M3.app, V3.mk.injEq]; grind

theorem app_id (v : V3) : M3.id.app v = v := by
  cases v; simp only [M3.id, M3.app, V3.mk.injEq]; grind

theorem app_add (P : M3) (u v : V3) : P.app (u.add v) = (P.app u).add (P.app v) := by
  cases P; cases u; cases v; simp only [M3.app, V3.add, V3.mk.injEq]; grind

theorem app_sub (P : M3) (u v : V3) : P.app (u.sub v) = (P.app u).sub (P.app v) := by
  cases P; cases u; cases v; simp only [M3.app, V3.sub, V3.mk.injEq]; grind

theorem rot_T {R : M3} (h : Rot R) : Rot R.T := by
  obtain ⟨h1, h2, h3⟩ := h
  exact ⟨by rw [T_T]; exact h2, by rw [T_T]; exact h1, by rw [det_T]; exact h3⟩

theorem rot_mul {P Q : M3} (hP : Rot P) (hQ : Rot Q) : Rot (P.mul Q) := by
  obtain ⟨p1, p2, p3⟩ := hP
  obtain ⟨q1, q2, q3⟩ := hQ
  refine ⟨?_, ?_, ?_⟩
  · rw [T_mul, mul_assoc', ← mul_assoc' P.T, p1, id_mul, q1]
  · rw [T_mul, mul_assoc', ← mul_assoc' Q, q2, id_mul, p2]
  · rw [det_mul, p3, q3, Rat.mul_one]

theorem rot_id : Rot M3.id := by
  refine ⟨?_, ?_, ?_⟩ <;> simp only [M3.T, M3.mul, M3.id, M3.det, M3.mk.injEq] <;> grind

/-- A rotation keeps squared lengths. -/
theorem nsq_app {R : M3} (h : R.T.mul R = M3.id) (v : V3) : (R.app v).nsq = v.nsq := by
  cases R; cases v
  simp only [M3.T, M3.mul, M3.id, M3.mk.injEq] at h
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := h
  simp only [M3.app, V3.nsq, V3.dot]
  grind

theorem motion_sub (R : M3) (t u v : V3) :
    (motion R t u).sub (motion R t v) = R.app (u.sub v) := by
  cases R; cases t; cases u; cases v
  simp only [motion, M3.app, V3.add, V3.sub, V3.mk.injEq]; grind

/-- A rigid motion keeps distances. -/
theorem dist_motion {R : M3} (h : Rot R) (t u v : V3) :
    ((motion R t u).sub (motion R t v)).nsq = (u.sub v).nsq := by
  rw [motion_sub, nsq_app h.1]

/-- Sum of squared deviations of paired points. -/
def ssd : List V3 → List V3 → Rat
  | x :: xs, y :: ys => (x.sub y).nsq + ssd xs ys
  | _, _ => 0

theorem ssd_motion {R : M3} (h : Rot R) (t : V3) (xs ys : List V3) :
    ssd (xs.map (motion R t)) (ys.map (motion R t)) = ssd xs ys := by
  induction xs generalizing ys with
  | nil => simp [ssd]
  | cons x xs ih =>
    cases ys with
    | nil => simp [ssd]
    | cons y ys => simp only [List.map_cons, ssd, ih, dist_motion h]

/-- `v` is the SSD of some proper superposition of `xs` onto `ys`. -/
def Fits (xs ys : List V3) (v : Rat) : Prop :=
  ∃ R t, Rot R ∧ ssd (xs.map (motion R t)) ys = v

theorem motion_comp (R P : M3) (t s : V3) (v : V3) :
    motion R t (motion P s v) = motion (R.mul P) (motion R t s) v := by
  cases R; cases P; cases t; cases s; cases v
  simp only [motion, M3.app, M3.mul, V3.add, V3.mk.injEq]; grind

theorem add_sub_cancel' (a b c : V3) : (a.add b).add (c.sub b) = a.add c := by
  cases a; cases b; cases c; simp only [V3.add, V3.sub, V3.mk.injEq]; grind

theorem add_assoc' (a b c : V3) : (a.add b).add c = a.add (b.add c) := by
  cases a; cases b; cases c; simp only [V3.add, V3.mk.injEq]; grind

theorem add_zero_sub_cancel (a b : V3) : (a.add b).add (V3.zero.sub b) = a := by
  cases a; cases b; simp only [V3.add, V3.sub, V3.zero, V3.mk.injEq]; grind

/-- Undo a motion: `Qᵀ` and `-Qᵀ u`. -/
def inv (Q : M3) (u : V3) : M3 × V3 := (Q.T, V3.zero.sub (Q.T.app u))

theorem motion_inv {Q : M3} (h : Rot Q) (u v : V3) :
    motion (inv Q u).1 (inv Q u).2 (motion Q u v) = v := by
  simp only [inv, motion]
  rw [app_add, add_zero_sub_cancel, ← app_mul, h.1, app_id]

theorem ssd_map_left (f : V3 → V3) (xs ys : List V3) (g : V3 → V3)
    (hg : ∀ a b, ((g a).sub (g b)).nsq = (a.sub b).nsq) :
    ssd (xs.map f) ys = ssd (xs.map (g ∘ f)) (ys.map g) := by
  induction xs generalizing ys with
  | nil => simp [ssd]
  | cons x xs ih =>
    cases ys with
    | nil => simp [ssd]
    | cons y ys => simp only [List.map_cons, ssd, ih, Function.comp, hg]

/-- Superposing after both moves: `Q R Pᵀ`, with the translation that sends
the moved mobile set where `Q` sends the old superposition. -/
def moved (P Q R : M3) (s u t : V3) : M3 × V3 :=
  let R' := Q.mul (R.mul P.T)
  (R', (motion Q u t).sub (R'.app s))

theorem moved_point {P Q R : M3} (hP : Rot P) (s u t x : V3) :
    motion (moved P Q R s u t).1 (moved P Q R s u t).2 (motion P s x) =
      motion Q u (motion R t x) := by
  simp only [moved, motion]
  rw [app_add, add_sub_cancel', ← app_mul, mul_assoc', mul_assoc', hP.1, mul_id, app_add,
    app_mul, add_assoc']

theorem fits_moved {xs ys : List V3} {v : Rat} {P Q : M3} (s u : V3)
    (hP : Rot P) (hQ : Rot Q) (hv : Fits xs ys v) :
    Fits (xs.map (motion P s)) (ys.map (motion Q u)) v := by
  obtain ⟨R, t, hR, hs⟩ := hv
  refine ⟨(moved P Q R s u t).1, (moved P Q R s u t).2, rot_mul hQ (rot_mul hR (rot_T hP)), ?_⟩
  rw [← hs, ssd_map_left (motion R t) xs ys (motion Q u) (fun a b => dist_motion hQ u a b),
    List.map_map]
  congr 1
  apply List.map_congr_left
  intro x _
  exact moved_point hP s u t x

/-- **The best-fit RMSD does not depend on the input poses.** Moving the
mobile set by one proper rigid motion and the reference by another leaves
the set of reachable SSD values (and so its minimum) unchanged. -/
theorem fits_invariant {xs ys : List V3} {v : Rat} {P Q : M3} (s u : V3)
    (hP : Rot P) (hQ : Rot Q) :
    Fits (xs.map (motion P s)) (ys.map (motion Q u)) v ↔ Fits xs ys v := by
  constructor
  · intro h
    have h' := fits_moved (inv P s).2 (inv Q u).2 (rot_T hP) (rot_T hQ) h
    simp only [List.map_map] at h'
    have ex : ∀ (A : M3) (a : V3), Rot A →
        ((motion A.T (inv A a).2) ∘ (motion A a)) = id := by
      intro A a hA; funext w; exact motion_inv hA a w
    rwa [ex P s hP, ex Q u hQ, List.map_id, List.map_id] at h'
  · exact fits_moved s u hP hQ

/-! ## Best translation -/

theorem sq_nonneg' (a : Rat) : 0 ≤ a * a := by
  rcases (Rat.le_total : (0:Rat) ≤ a ∨ a ≤ 0) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -a := by grind
    have := Rat.mul_nonneg h' h'
    grind

theorem nsq_nonneg (v : V3) : 0 ≤ v.nsq := by
  have := sq_nonneg' v.x; have := sq_nonneg' v.y; have := sq_nonneg' v.z
  simp only [V3.nsq, V3.dot]; grind


def vsum : List V3 → V3
  | [] => V3.zero
  | v :: vs => v.add (vsum vs)

def nsqSum : List V3 → Rat
  | [] => 0
  | v :: vs => v.nsq + nsqSum vs

def shift (t : V3) (ds : List V3) : List V3 := ds.map (·.add t)

theorem nsqSum_shift (t : V3) (ds : List V3) :
    nsqSum (shift t ds) = nsqSum ds + 2 * (vsum ds).dot t + ds.length * t.nsq := by
  induction ds with
  | nil =>
    simp [shift, nsqSum, vsum, V3.zero, V3.dot, V3.nsq]; grind
  | cons d ds ih =>
    simp only [shift, List.map_cons, nsqSum, vsum, List.length_cons] at ih ⊢
    rw [ih]
    cases d; cases t
    simp only [V3.add, V3.dot, V3.nsq]
    push_cast
    grind

/-- Any translation leaves at least `n Σ|dᵢ|² − |Σ dᵢ|²` (scaled by `n`). -/
theorem translate_bound (t : V3) (ds : List V3) :
    ds.length * nsqSum ds - (vsum ds).nsq ≤ ds.length * nsqSum (shift t ds) := by
  rw [nsqSum_shift]
  have key : ds.length * (nsqSum ds + 2 * (vsum ds).dot t + ds.length * t.nsq) -
      (ds.length * nsqSum ds - (vsum ds).nsq) =
      ((vsum ds).add (V3.smul ds.length t)).nsq := by
    cases (vsum ds); cases t
    simp only [V3.add, V3.smul, V3.dot, V3.nsq]
    grind
  have hnn := nsq_nonneg ((vsum ds).add (V3.smul ds.length t))
  grind

/-- The centroid shift `t = −(Σ dᵢ)/n` attains it. -/
theorem translate_attained (ds : List V3) (hn : ds ≠ []) :
    ds.length * nsqSum (shift (V3.smul (-1 / ds.length) (vsum ds)) ds) =
      ds.length * nsqSum ds - (vsum ds).nsq := by
  rw [nsqSum_shift]
  have hl : (ds.length : Rat) ≠ 0 := by
    have : ds.length ≠ 0 := by simpa using hn
    exact_mod_cast this
  cases (vsum ds)
  simp only [V3.smul, V3.dot, V3.nsq]
  grind

end Geom
