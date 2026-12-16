import Geom.Rigid

/-!
# Chirality from coordinates under rigid motions and reflections

`crates/chematic-3d/src/stereo3d.rs` labels a tetrahedral centre R or S by
the sign of `signed_volume(p1, p2, p3, p4) = det[p1 − p4, p2 − p4, p3 − p4]`
over its four neighbours in CIP order, and a double bond E or Z by the sign
of `n1 · n2` with `n1 = b1 × b2`, `n2 = b3 × b2` (the cosine of the
dihedral). CIP ranks depend only on the graph, so the label is a function of
those two signs. This file proves how they move with the coordinates:

* `vol_affine`: under any affine map `x ↦ A x + t`, the signed volume is
  multiplied by `det A`. Hence a proper motion (`Rot`) keeps it
  (`vol_rot`), and a map with `det A = −1` (a mirror) negates it
  (`vol_mirror`): R/S is kept by rotations and translations and swapped by
  reflections.
* `vol_swap12`, `vol_swap23`, `vol_swap34`: exchanging two neighbours
  negates the volume (so the label depends on the CIP order only through its
  parity).
* `dihedral_dot_orth`: for an orthogonal `A` (`Aᵀ A = I`, proper or not),
  `(A b1 × A b2) · (A b3 × A b2) = (b1 × b2) · (b3 × b2)`, by
  Binet–Cauchy (`binet_cauchy`) and `dot_orth`; with translations
  cancelling in the differences, E/Z is kept by rotations, translations and
  reflections (`dihedral_dot_motion`).
-/
namespace Geom

def V3.cross (u v : V3) : V3 :=
  ⟨u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x⟩

/-- `det[u, v, w]` with the vectors as rows, expanded as in `signed_volume`. -/
def triple (u v w : V3) : Rat :=
  u.x * (v.y * w.z - v.z * w.y) - u.y * (v.x * w.z - v.z * w.x) + u.z * (v.x * w.y - v.y * w.x)

/-- `signed_volume(p1, p2, p3, p4)`. -/
def vol (p1 p2 p3 p4 : V3) : Rat := triple (p1.sub p4) (p2.sub p4) (p3.sub p4)

theorem triple_app (A : M3) (u v w : V3) :
    triple (A.app u) (A.app v) (A.app w) = A.det * triple u v w := by
  cases A; cases u; cases v; cases w; simp only [triple, M3.app, M3.det]; grind

theorem motion_sub' (A : M3) (t u v : V3) :
    (motion A t u).sub (motion A t v) = A.app (u.sub v) := by
  cases A; cases t; cases u; cases v
  simp only [motion, M3.app, V3.add, V3.sub, V3.mk.injEq]; grind

theorem vol_affine (A : M3) (t p1 p2 p3 p4 : V3) :
    vol (motion A t p1) (motion A t p2) (motion A t p3) (motion A t p4) =
      A.det * vol p1 p2 p3 p4 := by
  simp only [vol, motion_sub', triple_app]

theorem vol_rot {R : M3} (h : Rot R) (t p1 p2 p3 p4 : V3) :
    vol (motion R t p1) (motion R t p2) (motion R t p3) (motion R t p4) = vol p1 p2 p3 p4 := by
  rw [vol_affine, h.2.2, Rat.one_mul]

theorem vol_mirror {A : M3} (h : A.det = -1) (t p1 p2 p3 p4 : V3) :
    vol (motion A t p1) (motion A t p2) (motion A t p3) (motion A t p4) = -vol p1 p2 p3 p4 := by
  rw [vol_affine, h]; grind

theorem vol_swap12 (a b c d : V3) : vol b a c d = -vol a b c d := by
  cases a; cases b; cases c; cases d; simp only [vol, triple, V3.sub]; grind

theorem vol_swap23 (a b c d : V3) : vol a c b d = -vol a b c d := by
  cases a; cases b; cases c; cases d; simp only [vol, triple, V3.sub]; grind

theorem vol_swap34 (a b c d : V3) : vol a b d c = -vol a b c d := by
  cases a; cases b; cases c; cases d; simp only [vol, triple, V3.sub]; grind

theorem binet_cauchy (a b c d : V3) :
    (a.cross b).dot (c.cross d) = a.dot c * b.dot d - a.dot d * b.dot c := by
  cases a; cases b; cases c; cases d; simp only [V3.cross, V3.dot]; grind

theorem dot_orth {A : M3} (h : A.T.mul A = M3.id) (u v : V3) :
    (A.app u).dot (A.app v) = u.dot v := by
  cases A; cases u; cases v
  simp only [M3.T, M3.mul, M3.id, M3.mk.injEq] at h
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := h
  simp only [M3.app, V3.dot]
  grind

theorem dihedral_dot_orth {A : M3} (h : A.T.mul A = M3.id) (b1 b2 b3 : V3) :
    ((A.app b1).cross (A.app b2)).dot ((A.app b3).cross (A.app b2)) =
      (b1.cross b2).dot (b3.cross b2) := by
  rw [binet_cauchy, binet_cauchy, dot_orth h, dot_orth h, dot_orth h, dot_orth h]

/-- E/Z's `n1 · n2` for `h1–a1=a2–h2` (`b1 = h1 − a1`, `b2 = a2 − a1`,
`b3 = h2 − a2`), as `dihedral` computes it. -/
def dihedralDot (a1 a2 h1 h2 : V3) : Rat :=
  ((h1.sub a1).cross (a2.sub a1)).dot ((h2.sub a2).cross (a2.sub a1))

theorem dihedral_dot_motion {A : M3} (h : A.T.mul A = M3.id) (t a1 a2 h1 h2 : V3) :
    dihedralDot (motion A t a1) (motion A t a2) (motion A t h1) (motion A t h2) =
      dihedralDot a1 a2 h1 h2 := by
  simp only [dihedralDot, motion_sub', dihedral_dot_orth h]

end Geom
