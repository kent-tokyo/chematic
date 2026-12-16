/-!
# Triangle smoothing of distance bounds

Distance geometry stores, for every pair of atoms, a lower and an upper
bound on their distance (RDKit's `BoundsMatrix`: upper bounds above the
diagonal, lower bounds below). Triangle smoothing tightens them with the
triangle inequality: `u(i,j) ≤ u(i,k) + u(k,j)` and
`l(i,j) ≥ l(i,k) − u(k,j)`, `l(i,j) ≥ l(j,k) − u(i,k)`.

`smooth` is RDKit's `DistGeom::triangleSmoothBounds` loop as written in
`crates/chematic-3d/src/rdkit_embed/dg.rs` (same visiting order, the same
`else if` between the two lower-bound updates, and the same `tol`
relaxation), on exact rationals.

* `smooth_sound`: for `tol ≤ 1`, every nonnegative distance function that satisfies the triangle
  inequality and the input bounds still satisfies the smoothed bounds. So
  smoothing never excludes a geometry that was allowed.
* `smooth_none`: if smoothing reports infeasible bounds, no such distance
  function exists.

Distances are any symmetric function with the triangle inequality: the
theorems hold for Euclidean distances of every 3D (or 4D) embedding in
particular, and need no square roots.
-/
namespace Geom.Smooth

/-- Raw `n × n` row-major matrix, as Rust's `BoundsMatrix`. -/
structure Mat where
  n : Nat
  data : Array Rat

def Mat.get (m : Mat) (i j : Nat) : Rat := m.data.getD (i * m.n + j) 0
def Mat.set (m : Mat) (a b : Nat) (v : Rat) : Mat := ⟨m.n, m.data.setIfInBounds (a * m.n + b) v⟩

def upper (m : Mat) (i j : Nat) : Rat := if i < j then m.get i j else m.get j i
def lower (m : Mat) (i j : Nat) : Rat := if i < j then m.get j i else m.get i j

theorem idx_inj {n i j a b : Nat} (hj : j < n) (hb : b < n) (h : i * n + j = a * n + b) :
    i = a ∧ j = b := by
  have h1 : (i * n + j) / n = i := by
    rw [Nat.mul_comm, Nat.mul_add_div (by omega), Nat.div_eq_of_lt hj, Nat.add_zero]
  have h2 : (a * n + b) / n = a := by
    rw [Nat.mul_comm, Nat.mul_add_div (by omega), Nat.div_eq_of_lt hb, Nat.add_zero]
  have hia : i = a := by rw [← h1, ← h2, h]
  subst hia
  omega

theorem get_set {m : Mat} {a b x y : Nat} {v : Rat} (hs : m.data.size = m.n * m.n)
    (ha : a < m.n) (hb : b < m.n) (hy : y < m.n) :
    (m.set a b v).get x y = if x = a ∧ y = b then v else m.get x y := by
  have hidx : a * m.n + b < m.data.size := by
    rw [hs]
    calc a * m.n + b < a * m.n + m.n := by omega
      _ = (a + 1) * m.n := by rw [Nat.succ_mul]
      _ ≤ m.n * m.n := Nat.mul_le_mul_right _ ha
  simp only [Mat.set, Mat.get, Array.getD_eq_getD_getElem?, Array.getElem?_setIfInBounds]
  by_cases e : x = a ∧ y = b
  · obtain ⟨rfl, rfl⟩ := e; simp [hidx]
  · have : a * m.n + b ≠ x * m.n + y := fun h => e (idx_inj hy hb h.symm)
    simp [this, e]

theorem set_n (m : Mat) (a b : Nat) (v : Rat) : (m.set a b v).n = m.n := rfl
theorem set_size (m : Mat) (a b : Nat) (v : Rat) :
    (m.set a b v).data.size = m.data.size := by simp [Mat.set]

/-- A symmetric distance function with the triangle inequality. -/
structure Metric (d : Nat → Nat → Rat) : Prop where
  nonneg : ∀ i j, 0 ≤ d i j
  symm : ∀ i j, d i j = d j i
  tri : ∀ i j k, d i j ≤ d i k + d k j

def Bounded (n : Nat) (d : Nat → Nat → Rat) (m : Mat) : Prop :=
  m.n = n ∧ m.data.size = n * n ∧
  ∀ i j, i < n → j < n → i ≠ j → lower m i j ≤ d i j ∧ d i j ≤ upper m i j

/-- One inner step `(k, i, j)` with `i < j`, `i ≠ k`, `j ≠ k`. -/
def step (tol : Rat) (k i j : Nat) (m : Mat) : Option Mat :=
  let uik := upper m i k
  let lik := lower m i k
  let ukj := upper m j k
  let m := if m.get i j > uik + ukj then m.set i j (uik + ukj) else m
  let d1 := lik - ukj
  let d2 := lower m j k - uik
  let m := if m.get j i < d1 then m.set j i d1 else if m.get j i < d2 then m.set j i d2 else m
  let l := m.get j i
  let u := m.get i j
  if tol > 0 ∧ (l - u) / l > 0 ∧ (l - u) / l < tol then some (m.set i j l)
  else if l - u > 0 then none
  else some m

/-- Rust's visiting order. -/
def order (n : Nat) : List (Nat × Nat × Nat) :=
  (List.range n).flatMap fun k =>
    ((List.range (n - 1)).filter (· ≠ k)).flatMap fun i =>
      ((List.range n).filter fun j => i < j ∧ j ≠ k).map fun j => (k, i, j)

def smooth (n : Nat) (tol : Rat) (m : Mat) : Option Mat :=
  (order n).foldlM (fun m (k, i, j) => step tol k i j m) m

theorem mem_order {n k i j : Nat} (h : (k, i, j) ∈ order n) :
    k < n ∧ i < j ∧ j < n ∧ i ≠ k ∧ j ≠ k := by
  simp only [order, List.mem_flatMap, List.mem_range, List.mem_filter, List.mem_map,
    Prod.mk.injEq, decide_eq_true_eq, ne_eq] at h
  obtain ⟨k', hk, i', ⟨hi, hik⟩, j', ⟨hj, hij, hjk⟩, h1, h2, h3⟩ := h
  subst h1 h2 h3
  exact ⟨hk, hij, hj, hik, hjk⟩

/-- The `tol` relaxation (`u := l` when `l` exceeds `u` by a relative
amount below `tol`) cannot cut off a distance, for `tol ≤ 1`. -/
theorem relax_ok {l u d tol : Rat} (h1 : l ≤ d) (h2 : d ≤ u) (h0 : 0 ≤ d) (ht : tol ≤ 1)
    (p : (l - u) / l > 0) (q : (l - u) / l < tol) : d ≤ l := by
  have hl : l ≠ 0 := by
    intro h; subst h; simp [Rat.div_def] at p
  have hq : (l - u) / l * l = l - u := Rat.div_mul_cancel hl
  rcases (show l < 0 ∨ 0 < l by grind) with hneg | hpos
  · have a : 0 < -l := by grind
    have b : 0 < 1 - (l - u) / l := by grind
    have c := Rat.mul_pos a b
    grind
  · have c := Rat.mul_pos p hpos
    grind

/-- Reading the bounds after a write to the upper entry of `(i, j)`. -/
theorem bounded_set_upper {n : Nat} {d : Nat → Nat → Rat} {m : Mat} {i j : Nat} {v : Rat}
    (hij : i < j) (hj : j < n) (hm : Bounded n d m) (hv : d i j ≤ v)
    (hd : ∀ a b, d a b = d b a) :
    Bounded n d (m.set i j v) := by
  obtain ⟨hn, hs, hb⟩ := hm
  have hi : i < n := Nat.lt_trans hij hj
  refine ⟨hn, by rw [set_size, hs], ?_⟩
  intro a b ha hb' hab
  obtain ⟨h1, h2⟩ := hb a b ha hb' hab
  have hs' : m.data.size = m.n * m.n := by rw [hn, hs]
  have g := fun x y (hy : y < n) => get_set (v := v) (x := x) (y := y) hs' (hn ▸ hi) (hn ▸ hj) (hn ▸ hy)
  simp only [upper, lower] at h1 h2 ⊢
  by_cases hab' : a < b
  · simp only [hab', if_true] at h1 h2 ⊢
    rw [g b a ha, g a b hb']
    refine ⟨by grind, ?_⟩
    by_cases e : a = i ∧ b = j
    · obtain ⟨rfl, rfl⟩ := e; simp only [and_self, if_true]; exact hv
    · simp only [e, if_false]; exact h2
  · simp only [hab', if_false] at h1 h2 ⊢
    rw [g a b hb', g b a ha]
    refine ⟨by grind, ?_⟩
    by_cases e : b = i ∧ a = j
    · obtain ⟨rfl, rfl⟩ := e; simp only [and_self, if_true]; rw [hd]; exact hv
    · simp only [e, if_false]; exact h2

theorem bounded_set_lower {n : Nat} {d : Nat → Nat → Rat} {m : Mat} {i j : Nat} {v : Rat}
    (hij : i < j) (hj : j < n) (hm : Bounded n d m) (hv : v ≤ d i j)
    (hd : ∀ a b, d a b = d b a) :
    Bounded n d (m.set j i v) := by
  obtain ⟨hn, hs, hb⟩ := hm
  have hi : i < n := Nat.lt_trans hij hj
  refine ⟨hn, by rw [set_size, hs], ?_⟩
  intro a b ha hb' hab
  obtain ⟨h1, h2⟩ := hb a b ha hb' hab
  have hs' : m.data.size = m.n * m.n := by rw [hn, hs]
  have g := fun x y (hy : y < n) => get_set (v := v) (x := x) (y := y) hs' (hn ▸ hj) (hn ▸ hi) (hn ▸ hy)
  simp only [upper, lower] at h1 h2 ⊢
  by_cases hab' : a < b
  · simp only [hab', if_true] at h1 h2 ⊢
    rw [g b a ha, g a b hb']
    refine ⟨?_, by grind⟩
    by_cases e : b = j ∧ a = i
    · obtain ⟨rfl, rfl⟩ := e; simp only [and_self, if_true]; exact hv
    · simp only [e, if_false]; exact h1
  · simp only [hab', if_false] at h1 h2 ⊢
    rw [g a b hb', g b a ha]
    refine ⟨?_, by grind⟩
    by_cases e : a = j ∧ b = i
    · obtain ⟨rfl, rfl⟩ := e; simp only [and_self, if_true]; rw [hd]; exact hv
    · simp only [e, if_false]; exact h1

/-- Entries of other pairs are unchanged by a write to `(a, b)`. -/
theorem bounds_set_other {n : Nat} {m : Mat} {a b x y : Nat} {v : Rat}
    (hn : m.n = n) (hs : m.data.size = n * n) (ha : a < n) (hb : b < n) (hx : x < n) (hy : y < n)
    (hne : ¬ ((x = a ∧ y = b) ∨ (y = a ∧ x = b))) :
    upper (m.set a b v) x y = upper m x y ∧ lower (m.set a b v) x y = lower m x y := by
  have hs' : m.data.size = m.n * m.n := by rw [hn, hs]
  have g := fun p q (hq : q < n) => get_set (v := v) (x := p) (y := q) hs' (hn ▸ ha) (hn ▸ hb) (hn ▸ hq)
  simp only [upper, lower]
  rw [g x y hy, g y x hx]
  constructor <;> split <;> grind

theorem step_sound {n : Nat} {d : Nat → Nat → Rat} (hd : Metric d) {tol : Rat} (ht : tol ≤ 1)
    {k i j : Nat} (hk : k < n) (hij : i < j) (hj : j < n) (hik : i ≠ k) (hjk : j ≠ k)
    {m m' : Mat} (hm : Bounded n d m) (hs : step tol k i j m = some m') :
    Bounded n d m' := by
  have hi : i < n := Nat.lt_trans hij hj
  have hm0 := hm
  obtain ⟨hn, hsz, hb⟩ := hm0
  have bik := hb i k hi hk hik
  have bjk := hb j k hj hk hjk
  have t1 := hd.tri i j k
  have t2 := hd.tri i k j
  have t4 := hd.tri j i k
  have t5 := hd.tri j k i
  have s1 := hd.symm i j
  have s2 := hd.symm j k
  have s3 := hd.symm i k
  -- upper update
  let m1 := if m.get i j > upper m i k + upper m j k then m.set i j (upper m i k + upper m j k) else m
  have b1 : Bounded n d m1 := by
    simp only [m1]; split
    · exact bounded_set_upper hij hj hm (by grind) hd.symm
    · exact hm
  have e1 : upper m1 j k = upper m j k ∧ lower m1 j k = lower m j k := by
    simp only [m1]; split
    · exact bounds_set_other hn hsz hi hj hj hk (by omega)
    · exact ⟨rfl, rfl⟩
  -- lower update
  let d1 := lower m i k - upper m j k
  let d2 := lower m1 j k - upper m i k
  let m2 := if m1.get j i < d1 then m1.set j i d1 else if m1.get j i < d2 then m1.set j i d2 else m1
  have b2 : Bounded n d m2 := by
    simp only [m2]
    split
    · exact bounded_set_lower hij hj b1 (by simp only [d1]; grind) hd.symm
    · split
      · refine bounded_set_lower hij hj b1 ?_ hd.symm
        simp only [d2, e1.2]; grind
      · exact b1
  have bij := b2.2.2 i j hi hj (Nat.ne_of_lt hij)
  simp only [upper, lower, hij, if_true] at bij
  have hs' : (if tol > 0 ∧ (m2.get j i - m2.get i j) / m2.get j i > 0 ∧
      (m2.get j i - m2.get i j) / m2.get j i < tol
      then some (m2.set i j (m2.get j i))
      else if m2.get j i - m2.get i j > 0 then none else some m2) = some m' := hs
  split at hs'
  · rename_i hc
    simp only [Option.some.injEq] at hs'
    subst hs'
    exact bounded_set_upper hij hj b2
      (relax_ok bij.1 bij.2 (hd.nonneg i j) ht hc.2.1 hc.2.2) hd.symm
  · split at hs'
    · simp at hs'
    · simp only [Option.some.injEq] at hs'
      subst hs'
      exact b2

theorem foldlM_sound {n : Nat} {d : Nat → Nat → Rat} (hd : Metric d) {tol : Rat} (ht : tol ≤ 1) :
    ∀ (steps : List (Nat × Nat × Nat)), (∀ s ∈ steps, s ∈ order n) →
    ∀ (m m' : Mat), Bounded n d m →
      steps.foldlM (fun m (k, i, j) => step tol k i j m) m = some m' → Bounded n d m'
  | [], _, m, m', hm, h => by simp only [List.foldlM_nil, Option.pure_def, Option.some.injEq] at h; exact h ▸ hm
  | (k, i, j) :: rest, hin, m, m', hm, h => by
    simp only [List.foldlM_cons] at h
    cases hs : step tol k i j m with
    | none => simp [hs] at h
    | some m1 =>
      simp only [hs, Option.bind_eq_bind, Option.bind_some] at h
      have ho := mem_order (hin _ (List.mem_cons_self))
      exact foldlM_sound hd ht rest (fun s hs => hin s (List.mem_cons_of_mem _ hs)) m1 m'
        (step_sound hd ht ho.1 ho.2.1 ho.2.2.1 ho.2.2.2.1 ho.2.2.2.2 hm hs) h

/-- **Smoothing never excludes an allowed geometry.** -/
theorem smooth_sound {n : Nat} {d : Nat → Nat → Rat} (hd : Metric d) {tol : Rat} (ht : tol ≤ 1)
    {m m' : Mat} (hm : Bounded n d m) (h : smooth n tol m = some m') : Bounded n d m' :=
  foldlM_sound hd ht (order n) (fun _ h => h) m m' hm h

theorem step_none {n : Nat} {d : Nat → Nat → Rat} (hd : Metric d) {tol : Rat}
    {k i j : Nat} (hk : k < n) (hij : i < j) (hj : j < n) (hik : i ≠ k) (hjk : j ≠ k)
    {m : Mat} (hm : Bounded n d m) (hs : step tol k i j m = none) : False := by
  have hi : i < n := Nat.lt_trans hij hj
  have hm0 := hm
  obtain ⟨hn, hsz, hb⟩ := hm0
  have bik := hb i k hi hk hik
  have bjk := hb j k hj hk hjk
  have t1 := hd.tri i j k
  have t2 := hd.tri i k j
  have t4 := hd.tri j i k
  have t5 := hd.tri j k i
  have s1 := hd.symm i j
  have s2 := hd.symm j k
  have s3 := hd.symm i k
  -- upper update
  let m1 := if m.get i j > upper m i k + upper m j k then m.set i j (upper m i k + upper m j k) else m
  have b1 : Bounded n d m1 := by
    simp only [m1]; split
    · exact bounded_set_upper hij hj hm (by grind) hd.symm
    · exact hm
  have e1 : upper m1 j k = upper m j k ∧ lower m1 j k = lower m j k := by
    simp only [m1]; split
    · exact bounds_set_other hn hsz hi hj hj hk (by omega)
    · exact ⟨rfl, rfl⟩
  -- lower update
  let d1 := lower m i k - upper m j k
  let d2 := lower m1 j k - upper m i k
  let m2 := if m1.get j i < d1 then m1.set j i d1 else if m1.get j i < d2 then m1.set j i d2 else m1
  have b2 : Bounded n d m2 := by
    simp only [m2]
    split
    · exact bounded_set_lower hij hj b1 (by simp only [d1]; grind) hd.symm
    · split
      · refine bounded_set_lower hij hj b1 ?_ hd.symm
        simp only [d2, e1.2]; grind
      · exact b1
  have bij := b2.2.2 i j hi hj (Nat.ne_of_lt hij)
  simp only [upper, lower, hij, if_true] at bij
  have hs' : (if tol > 0 ∧ (m2.get j i - m2.get i j) / m2.get j i > 0 ∧
      (m2.get j i - m2.get i j) / m2.get j i < tol
      then some (m2.set i j (m2.get j i))
      else if m2.get j i - m2.get i j > 0 then none else some m2) = none := hs
  split at hs'
  · simp at hs'
  · split at hs'
    · grind
    · simp at hs'

/-- **Reported infeasibility is real**: if smoothing fails, no distance
function with the triangle inequality satisfies the input bounds. -/
theorem smooth_none {n : Nat} {d : Nat → Nat → Rat} (hd : Metric d) {tol : Rat} (ht : tol ≤ 1)
    {m : Mat} (hm : Bounded n d m) (h : smooth n tol m = none) : False := by
  unfold smooth at h
  suffices ∀ (steps : List (Nat × Nat × Nat)), (∀ s ∈ steps, s ∈ order n) →
      ∀ (m : Mat), Bounded n d m →
        steps.foldlM (fun m (k, i, j) => step tol k i j m) m = none → False from
    this (order n) (fun _ h => h) m hm h
  intro steps
  induction steps with
  | nil => intro _ m _ h; simp at h
  | cons s rest ih =>
    obtain ⟨k, i, j⟩ := s
    intro hin m hm h
    have ho := mem_order (hin _ (List.mem_cons_self))
    simp only [List.foldlM_cons] at h
    cases hs : step tol k i j m with
    | none => exact step_none hd ho.1 ho.2.1 ho.2.2.1 ho.2.2.2.1 ho.2.2.2.2 hm hs
    | some m1 =>
      simp only [hs, Option.bind_eq_bind, Option.bind_some] at h
      exact ih (fun s hs => hin s (List.mem_cons_of_mem _ hs)) m1
        (step_sound hd ht ho.1 ho.2.1 ho.2.2.1 ho.2.2.2.1 ho.2.2.2.2 hm hs) h

end Geom.Smooth
