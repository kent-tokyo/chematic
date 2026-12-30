import Geom.Rigid

/-!
# Periodic images within a cutoff (exact rational model)

A lattice has rows `a1 a2 a3`; reciprocal rows `b1 b2 b3` satisfy
`aᵢ · bⱼ = δᵢⱼ`. A site pair at fractional offset `raw` has, for the image
shift `n : ℤ³`, the displacement `cart (raw + n)`.

* `image_range`: every image within distance `c` has each shift component in
  any integer range that covers `[-H - raw, H - raw]`, where `H ≥ 0` and
  `c² |bⱼ|² ≤ H²`. So a finite box holds every neighbor. Rust's
  `axis_bound` + `padded_axis_range` takes such a range with `H = c |bⱼ|`.
* `min_image_global`: the smallest displacement over a box that covers the
  images not longer than one of its own candidates is the smallest over all
  integer shifts.
* `shared_range`: one range built from the extreme offsets of all pairs
  covers every pair (the cell list's image index).
* `bins_adjacent`: two points within `c` of each other fall in the same or
  in neighbouring Cartesian bins of width `s ≥ c`, so a scan of the
  neighbouring bins sees every pair.
-/
namespace Geom.Periodic
open Geom

structure Lattice where
  a1 : V3
  a2 : V3
  a3 : V3

/-- `b` is the reciprocal basis of `a`. -/
structure Recip (a b : Lattice) : Prop where
  h11 : V3.dot a.a1 b.a1 = 1
  h12 : V3.dot a.a1 b.a2 = 0
  h13 : V3.dot a.a1 b.a3 = 0
  h21 : V3.dot a.a2 b.a1 = 0
  h22 : V3.dot a.a2 b.a2 = 1
  h23 : V3.dot a.a2 b.a3 = 0
  h31 : V3.dot a.a3 b.a1 = 0
  h32 : V3.dot a.a3 b.a2 = 0
  h33 : V3.dot a.a3 b.a3 = 1

/-- Cartesian position of fractional coordinates `f`. -/
def cart (a : Lattice) (f : V3) : V3 :=
  ((V3.smul f.x a.a1).add (V3.smul f.y a.a2)).add (V3.smul f.z a.a3)

/-- `raw + n`. -/
def shift (raw : V3) (n : Int × Int × Int) : V3 :=
  ⟨raw.x + (n.1 : Rat), raw.y + (n.2.1 : Rat), raw.z + (n.2.2 : Rat)⟩

theorem sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have := Rat.mul_nonneg h' h'
    grind

theorem nsq_nonneg (v : V3) : 0 ≤ V3.nsq v := by
  have := sq_nonneg v.x
  have := sq_nonneg v.y
  have := sq_nonneg v.z
  simp only [V3.nsq, V3.dot]; grind

/-- Cauchy–Schwarz, from Lagrange's identity. -/
theorem cauchy_schwarz (u v : V3) :
    V3.dot u v * V3.dot u v ≤ V3.nsq u * V3.nsq v := by
  have h := nsq_nonneg ⟨u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x⟩
  have e : V3.nsq u * V3.nsq v = V3.dot u v * V3.dot u v +
      V3.nsq ⟨u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x⟩ := by
    simp only [V3.nsq, V3.dot]; grind
  grind

/-- A value whose square is at most `H²` lies in `[-H, H]`. -/
theorem abs_le_of_sq {x H : Rat} (hH : 0 ≤ H) (h : x * x ≤ H * H) : -H ≤ x ∧ x ≤ H := by
  have key : ∀ y : Rat, y * y ≤ H * H → y ≤ H := by
    intro y hy
    by_cases hle : y ≤ H
    · exact hle
    · have h1 : 0 < y - H := by grind
      have h2 : 0 < y + H := by grind
      have := Rat.mul_pos h1 h2
      have e : (y - H) * (y + H) = y * y - H * H := by grind
      grind
  refine ⟨?_, key x h⟩
  have := key (-x) (by have e : -x * -x = x * x := by grind
                       rw [e]; exact h)
  grind

/-- The reciprocal rows read the fractional coefficients back. -/
theorem dot_cart {a b : Lattice} (r : Recip a b) (f : V3) :
    V3.dot (cart a f) b.a1 = f.x ∧ V3.dot (cart a f) b.a2 = f.y ∧
      V3.dot (cart a f) b.a3 = f.z := by
  have expand : ∀ w : V3, V3.dot (cart a f) w =
      f.x * V3.dot a.a1 w + f.y * V3.dot a.a2 w + f.z * V3.dot a.a3 w := by
    intro w; simp only [cart, V3.dot, V3.add, V3.smul]; grind
  refine ⟨?_, ?_, ?_⟩
  · rw [expand, r.h11, r.h21, r.h31]; grind
  · rw [expand, r.h12, r.h22, r.h32]; grind
  · rw [expand, r.h13, r.h23, r.h33]; grind

theorem coeff_bound (v w : V3) {c2 H : Rat} (hH : 0 ≤ H) (hv : V3.nsq v ≤ c2)
    (hw : c2 * V3.nsq w ≤ H * H) : -H ≤ V3.dot v w ∧ V3.dot v w ≤ H := by
  have h1 := cauchy_schwarz v w
  have h2 : V3.nsq v * V3.nsq w ≤ c2 * V3.nsq w :=
    Rat.mul_le_mul_of_nonneg_right hv (nsq_nonneg w)
  exact abs_le_of_sq hH (by grind)

/-- One axis: an integer shift `n` with `raw + n ∈ [-H, H]` is in every
integer range covering `[-H - raw, H - raw]`. -/
theorem in_range {raw H : Rat} {n lo hi : Int} (h : -H ≤ raw + n ∧ raw + n ≤ H)
    (hlo : (lo : Rat) ≤ -H - raw) (hhi : H - raw ≤ (hi : Rat)) : lo ≤ n ∧ n ≤ hi := by
  constructor
  · exact Rat.intCast_le_intCast.mp (by grind)
  · exact Rat.intCast_le_intCast.mp (by grind)

/-- Per-axis facts about a search box for squared cutoff `c2`. -/
structure Box (b : Lattice) (c2 : Rat) (raw : V3) (lo hi : Int × Int × Int) : Prop where
  axis : ∃ H1 H2 H3 : Rat,
    (0 ≤ H1 ∧ c2 * V3.nsq b.a1 ≤ H1 * H1 ∧ (lo.1 : Rat) ≤ -H1 - raw.x ∧ H1 - raw.x ≤ (hi.1 : Rat)) ∧
    (0 ≤ H2 ∧ c2 * V3.nsq b.a2 ≤ H2 * H2 ∧ (lo.2.1 : Rat) ≤ -H2 - raw.y ∧
      H2 - raw.y ≤ (hi.2.1 : Rat)) ∧
    (0 ≤ H3 ∧ c2 * V3.nsq b.a3 ≤ H3 * H3 ∧ (lo.2.2 : Rat) ≤ -H3 - raw.z ∧
      H3 - raw.z ≤ (hi.2.2 : Rat))

def Within (lo hi n : Int × Int × Int) : Prop :=
  (lo.1 ≤ n.1 ∧ n.1 ≤ hi.1) ∧ (lo.2.1 ≤ n.2.1 ∧ n.2.1 ≤ hi.2.1) ∧
    (lo.2.2 ≤ n.2.2 ∧ n.2.2 ≤ hi.2.2)

/-- No neighbor is missed: an image within the cutoff is in the box. -/
theorem image_range {a b : Lattice} (r : Recip a b) {c2 : Rat} {raw : V3}
    {lo hi : Int × Int × Int} (box : Box b c2 raw lo hi) (n : Int × Int × Int)
    (h : V3.nsq (cart a (shift raw n)) ≤ c2) : Within lo hi n := by
  obtain ⟨H1, H2, H3, h1, h2, h3⟩ := box.axis
  obtain ⟨d1, d2, d3⟩ := dot_cart r (shift raw n)
  have c1 := coeff_bound _ b.a1 h1.1 h h1.2.1
  have c2' := coeff_bound _ b.a2 h2.1 h h2.2.1
  have c3 := coeff_bound _ b.a3 h3.1 h h3.2.1
  rw [d1] at c1; rw [d2] at c2'; rw [d3] at c3
  exact ⟨in_range c1 h1.2.2.1 h1.2.2.2, in_range c2' h2.2.2.1 h2.2.2.2,
    in_range c3 h3.2.2.1 h3.2.2.2⟩

/-- The minimum over the box is the minimum over every integer shift, when
the box is built for a squared distance `c2` that one of its candidates
(`n0`) does not exceed. -/
theorem min_image_global {a b : Lattice} (r : Recip a b) {c2 : Rat} {raw : V3}
    {lo hi : Int × Int × Int} (box : Box b c2 raw lo hi) (best : Rat) (n0 : Int × Int × Int)
    (h0 : V3.nsq (cart a (shift raw n0)) ≤ c2)
    (hbest : ∀ n, Within lo hi n → best ≤ V3.nsq (cart a (shift raw n)))
    (n : Int × Int × Int) : best ≤ V3.nsq (cart a (shift raw n)) := by
  by_cases h : V3.nsq (cart a (shift raw n)) ≤ c2
  · exact hbest n (image_range r box n h)
  · have := hbest n0 (image_range r box n0 h0)
    grind

/-- One image range for all pairs: built from the smallest and largest offset
on an axis, it covers the range each pair needs. -/
theorem shared_range {raw rmin rmax H : Rat} {lo hi : Int} (h1 : rmin ≤ raw) (h2 : raw ≤ rmax)
    (hlo : (lo : Rat) ≤ -H - rmax) (hhi : H - rmin ≤ (hi : Rat)) :
    (lo : Rat) ≤ -H - raw ∧ H - raw ≤ (hi : Rat) := by
  constructor <;> grind

/-- Points within `c` of each other differ by at most `c` on every axis. -/
theorem component_le (u v : V3) {c : Rat} (hc : 0 ≤ c) (h : V3.nsq (u.sub v) ≤ c * c) :
    (-c ≤ u.x - v.x ∧ u.x - v.x ≤ c) ∧ (-c ≤ u.y - v.y ∧ u.y - v.y ≤ c) ∧
      (-c ≤ u.z - v.z ∧ u.z - v.z ≤ c) := by
  have hx := sq_nonneg (u.x - v.x)
  have hy := sq_nonneg (u.y - v.y)
  have hz := sq_nonneg (u.z - v.z)
  simp only [V3.nsq, V3.dot, V3.sub] at h
  exact ⟨abs_le_of_sq hc (by grind), abs_le_of_sq hc (by grind), abs_le_of_sq hc (by grind)⟩

/-- Bin `k` of width `s` holds `x`. -/
def InBin (s x : Rat) (k : Int) : Prop := (k : Rat) * s ≤ x ∧ x < ((k : Rat) + 1) * s

theorem bin_le {s c x y : Rat} {k l : Int} (hs : 0 < s) (hcs : c ≤ s) (h : x - y ≤ c)
    (hk : InBin s x k) (hl : InBin s y l) : k ≤ l + 1 := by
  by_cases hkl : k ≤ l + 1
  · exact hkl
  · have h2 : l + 2 ≤ k := by omega
    have h3 : ((l + 2 : Int) : Rat) ≤ (k : Rat) := Rat.intCast_le_intCast.mpr h2
    have h4 : ((l + 2 : Int) : Rat) * s ≤ (k : Rat) * s :=
      Rat.mul_le_mul_of_nonneg_right h3 (Rat.le_of_lt hs)
    have e : ((l + 2 : Int) : Rat) * s = ((l : Rat) + 1) * s + s := by
      rw [Rat.intCast_add]; grind
    have h5 := hk.1
    have h6 := hl.2
    grind

/-- Two points within `c` are in the same or neighbouring bins of width
`s ≥ c`. -/
theorem bins_adjacent {s c x y : Rat} {k l : Int} (hs : 0 < s) (hcs : c ≤ s)
    (h : -c ≤ x - y ∧ x - y ≤ c) (hk : InBin s x k) (hl : InBin s y l) :
    k - 1 ≤ l ∧ l ≤ k + 1 := by
  have h1 := bin_le hs hcs h.2 hk hl
  have h2 := bin_le (c := c) hs hcs (by grind : y - x ≤ c) hl hk
  omega

/-! ### The executable enumeration the checker uses -/

/-- The integers from `lo` to `hi`. -/
def irange (lo hi : Int) : List Int :=
  (List.range (hi - lo + 1).toNat).map (fun (k : Nat) => lo + (k : Int))

theorem mem_irange (lo hi x : Int) : x ∈ irange lo hi ↔ lo ≤ x ∧ x ≤ hi := by
  simp only [irange, List.mem_map, List.mem_range]
  constructor
  · rintro ⟨k, hk, rfl⟩; omega
  · intro h; exact ⟨(x - lo).toNat, by omega, by omega⟩

def boxList (lo hi : Int × Int × Int) : List (Int × Int × Int) :=
  (irange lo.1 hi.1).flatMap fun x =>
    (irange lo.2.1 hi.2.1).flatMap fun y =>
      (irange lo.2.2 hi.2.2).map fun z => (x, y, z)

theorem mem_boxList (lo hi n : Int × Int × Int) : n ∈ boxList lo hi ↔ Within lo hi n := by
  obtain ⟨x, y, z⟩ := n
  simp only [boxList, List.mem_flatMap, List.mem_map, mem_irange, Within, Prod.mk.injEq]
  constructor
  · rintro ⟨x', hx, y', hy, z', hz, rfl, rfl, rfl⟩; exact ⟨hx, hy, hz⟩
  · rintro ⟨hx, hy, hz⟩; exact ⟨x, hx, y, hy, z, hz, rfl, rfl, rfl⟩

/-- The shifts of the box whose image is within squared distance `c2`. -/
def images (a : Lattice) (raw : V3) (c2 : Rat) (lo hi : Int × Int × Int) :
    List (Int × Int × Int) :=
  (boxList lo hi).filter fun n => decide (V3.nsq (cart a (shift raw n)) ≤ c2)

/-- The list holds exactly the images within the cutoff, over all of `ℤ³`. -/
theorem mem_images {a b : Lattice} (r : Recip a b) {c2 : Rat} {raw : V3}
    {lo hi : Int × Int × Int} (box : Box b c2 raw lo hi) (n : Int × Int × Int) :
    n ∈ images a raw c2 lo hi ↔ V3.nsq (cart a (shift raw n)) ≤ c2 := by
  simp only [images, List.mem_filter, mem_boxList, decide_eq_true_eq]
  exact ⟨fun h => h.2, fun h => ⟨image_range r box n h, h⟩⟩

end Geom.Periodic
