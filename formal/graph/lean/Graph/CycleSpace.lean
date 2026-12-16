/-!
# The cycle space and cycle bases

Bonds `0 … m-1` of a graph are the coordinates of vectors over GF(2); a
vector is a set of bonds (`V := Nat → Bool`, `false` outside `0 … m-1`).
The **cycle space** is the set of bond sets in which every atom has an even
number of bonds (`InSpace`); the edge set of every cycle is in it, and it is
closed under XOR (`inSpace_comb`).

A list of rings is a **cycle basis** when its bond sets are independent
(`Independent`: only the empty selection XORs to zero) and span the cycle
space (every vector in it is the XOR of some of them). SSSR is by definition a
cycle basis of minimum total size.

`checkBasis` is the executable check run on every ring set Rust returns:

* every ring is a simple cycle of the graph (`IsRing`), and its bond set is
  in the cycle space;
* a spanning forest `F` of the graph is computed and certified by a peeling
  order (each forest bond has an end atom touched by no later forest bond);
  `K`, the bonds outside `F`, must number exactly as many as the rings
  (`m - n + c`, the cycle rank);
* the rings restricted to `K` form a square matrix `A`; an inverse `B` is
  computed by elimination and **checked**: `A·B = I` and `B·A = I`.

`checkBasis_sound`: if the check passes, the rings are simple cycles,
independent, and every bond set in the cycle space is the XOR of a subset of
them, i.e. they are a cycle basis. Only the checks are trusted; the forest,
the peeling order and `B` may come from any computation.
-/
namespace Graph.CycleSpace

/-! ## Vectors over GF(2) -/

abbrev V := Nat → Bool

def zero : V := fun _ => false

def vxor (x y : V) : V := fun j => xor (x j) (y j)

/-- XOR of the rows `a i` with `x i = true`. -/
def comb (x : Nat → Bool) : List V → V
  | [] => zero
  | a :: A => vxor (if x 0 then a else zero) (comb (fun i => x (i + 1)) A)

/-- XOR of a list of bits selected by `x` (one coordinate of `comb`). -/
def combB (x : Nat → Bool) : List Bool → Bool
  | [] => false
  | a :: A => xor (x 0 && a) (combB (fun i => x (i + 1)) A)

theorem comb_apply (x : Nat → Bool) (A : List V) (j : Nat) :
    comb x A j = combB x (A.map fun a => a j) := by
  induction A generalizing x with
  | nil => rfl
  | cons a A ih =>
    simp only [comb, combB, vxor, List.map, ih]
    cases x 0 <;> simp [zero]

theorem combB_congr {x y : Nat → Bool} {A : List Bool} (h : ∀ i < A.length, x i = y i) :
    combB x A = combB y A := by
  induction A generalizing x y with
  | nil => rfl
  | cons a A ih =>
    simp only [combB]
    rw [h 0 (by simp), ih (fun i hi => h (i + 1) (by simp; omega))]

theorem comb_congr {x y : Nat → Bool} {A : List V} (h : ∀ i < A.length, x i = y i) :
    comb x A = comb y A := by
  funext j; rw [comb_apply, comb_apply]; exact combB_congr (by simpa using h)

theorem combB_rows {x : Nat → Bool} : ∀ {A B : List Bool}, A.length = B.length →
    (∀ i < A.length, x i = true → A[i]? = B[i]?) → combB x A = combB x B
  | [], [], _, _ => rfl
  | a :: A, b :: B, hl, h => by
    simp only [combB]
    have h0 := h 0 (by simp)
    have : (x 0 && a) = (x 0 && b) := by
      cases hx : x 0
      · rfl
      · simpa using h0 hx
    rw [this, combB_rows (x := fun i => x (i + 1)) (by simpa using hl)
      (fun i hi hx => by simpa using h (i + 1) (by simp; omega) hx)]

theorem combB_zero (A : List Bool) : combB (fun _ => false) A = false := by
  induction A with
  | nil => rfl
  | cons a A ih => simp [combB, ih]

theorem comb_zero (A : List V) : comb (fun _ => false) A = zero := by
  funext j; rw [comb_apply, combB_zero]; rfl

theorem combB_xor (x y : Nat → Bool) (A : List Bool) :
    combB (fun i => xor (x i) (y i)) A = xor (combB x A) (combB y A) := by
  induction A generalizing x y with
  | nil => rfl
  | cons a A ih =>
    simp only [combB]
    rw [ih (fun i => x (i + 1)) (fun i => y (i + 1))]
    cases x 0 <;> cases y 0 <;> cases a <;> simp

theorem comb_vxor (x y : Nat → Bool) (A : List V) :
    comb (vxor x y) A = vxor (comb x A) (comb y A) := by
  funext j; simp only [comb_apply, vxor]; exact combB_xor x y _

theorem combB_of_rows_zero {x : Nat → Bool} {A : List Bool} (h : ∀ a ∈ A, a = false) :
    combB x A = false := by
  induction A generalizing x with
  | nil => rfl
  | cons a A ih =>
    simp only [combB, h a (by simp), Bool.and_false, Bool.false_xor]
    exact ih (fun b hb => h b (by simp [hb]))

/-- `(x·A)·B = x·(A·B)`, with `A·B` the rows `a·B`. -/
theorem comb_assoc (x : Nat → Bool) (A B : List V) :
    comb (comb x A) B = comb x (A.map fun a => comb a B) := by
  induction A generalizing x with
  | nil => exact comb_zero B
  | cons a A ih =>
    simp only [comb, List.map]
    rw [comb_vxor, ih]
    congr 1
    cases x 0
    · exact comb_zero B
    · rfl

/-! ## Identity rows -/

def unit (i : Nat) : V := fun j => j == i

theorem combB_units (x : Nat → Bool) (j : Nat) : ∀ (k s : Nat),
    combB x ((List.range' s k).map fun i => unit i j) = (decide (s ≤ j ∧ j < s + k) && x (j - s))
  | 0, s => by simp [combB]; omega
  | k + 1, s => by
    rw [List.range'_succ, List.map_cons, combB, combB_units (fun i => x (i + 1)) j k (s + 1)]
    simp only [unit]
    rcases Nat.lt_or_ge j s with hlt | hge
    · have e1 : (j == s) = false := by simp; omega
      have e2 : decide (s + 1 ≤ j ∧ j < s + 1 + k) = false := by simp; omega
      have e3 : decide (s ≤ j ∧ j < s + (k + 1)) = false := by simp; omega
      rw [e1, e2, e3]; simp
    · rcases Nat.eq_or_lt_of_le hge with heq | hgt
      · subst heq
        have e2 : decide (s + 1 ≤ s ∧ s < s + 1 + k) = false := by simp; omega
        have e3 : decide (s ≤ s ∧ s < s + (k + 1)) = true := by simp
        rw [e2, e3]; simp
      · have e1 : (j == s) = false := by simp; omega
        have e4 : j - (s + 1) + 1 = j - s := by omega
        have e5 : decide (s + 1 ≤ j ∧ j < s + 1 + k) = decide (s ≤ j ∧ j < s + (k + 1)) := by
          apply decide_eq_decide.mpr; omega
        rw [e1, e5, e4]; simp

/-- On coordinates `j < k`, `x · I = x`. -/
theorem comb_units (x : Nat → Bool) {k j : Nat} (hj : j < k) :
    comb x ((List.range k).map unit) j = x j := by
  rw [comb_apply, List.map_map, List.range_eq_range']
  have := combB_units x j k 0
  simp only [Function.comp_def] at this ⊢
  rw [this]; simp [hj]

theorem combB_false {x : Nat → Bool} : ∀ {A : List Bool},
    (∀ i (h : i < A.length), (x i && A[i]) = false) → combB x A = false
  | [], _ => rfl
  | a :: A, h => by
    simp only [combB]
    rw [show (x 0 && a) = false from h 0 (by simp),
      combB_false (x := fun i => x (i + 1)) (fun i hi => h (i + 1) (by simp; omega))]
    rfl

theorem combB_single (f : Nat → Bool) : ∀ (k s e : Nat) (x : Nat → Bool), e < k →
    (∀ i < k, (x i && f (s + i)) = (i == e)) → combB x ((List.range' s k).map f) = true
  | 0, _, _, _, he, _ => absurd he (Nat.not_lt_zero _)
  | k + 1, s, e, x, he, h => by
    rw [List.range'_succ, List.map_cons, combB]
    cases e with
    | zero =>
      rw [show (x 0 && f s) = true by simpa using h 0 (by omega)]
      rw [combB_false]
      · rfl
      · intro i hi
        simp only [List.length_map, List.length_range'] at hi
        simp only [List.getElem_map, List.getElem_range']
        have := h (i + 1) (by omega)
        rw [show s + (i + 1) = s + 1 + 1 * i by omega] at this
        simpa using this
    | succ e =>
      rw [show (x 0 && f s) = false by simpa using h 0 (by omega)]
      rw [combB_single f k (s + 1) e (fun i => x (i + 1)) (by omega)]
      · rfl
      · intro i hi
        have := h (i + 1) (by omega)
        rw [show s + (i + 1) = s + 1 + i by omega] at this
        simpa using this

/-! ## The cycle space of a graph -/

/-- Bond `j` touches atom `v`. -/
def inc (bonds : List (Nat × Nat)) (j v : Nat) : Bool :=
  match bonds[j]? with
  | some e => e.1 == v || e.2 == v
  | none => false

/-- Parity of the number of bonds of `x` at atom `v`. -/
def par (bonds : List (Nat × Nat)) (x : V) (v : Nat) : Bool :=
  combB x ((List.range bonds.length).map fun j => inc bonds j v)

/-- `x` is a set of bonds in which every atom has an even number of bonds. -/
def InSpace (bonds : List (Nat × Nat)) (x : V) : Prop :=
  (∀ j, bonds.length ≤ j → x j = false) ∧ ∀ v, par bonds x v = false

theorem par_vxor (bonds : List (Nat × Nat)) (x y : V) (v : Nat) :
    par bonds (vxor x y) v = xor (par bonds x v) (par bonds y v) := combB_xor x y _

theorem inSpace_zero (bonds : List (Nat × Nat)) : InSpace bonds zero :=
  ⟨fun _ _ => rfl, fun _ => combB_zero _⟩

theorem inSpace_vxor {bonds : List (Nat × Nat)} {x y : V} (hx : InSpace bonds x)
    (hy : InSpace bonds y) : InSpace bonds (vxor x y) := by
  refine ⟨fun j hj => ?_, fun v => ?_⟩
  · simp [vxor, hx.1 j hj, hy.1 j hj]
  · rw [par_vxor, hx.2 v, hy.2 v]; rfl

theorem inSpace_comb {bonds : List (Nat × Nat)} : ∀ (x : Nat → Bool) (R : List V),
    (∀ r ∈ R, InSpace bonds r) → InSpace bonds (comb x R)
  | _, [], _ => inSpace_zero bonds
  | x, r :: R, h => by
    simp only [comb]
    apply inSpace_vxor
    · cases x 0
      · exact inSpace_zero bonds
      · exact h r (by simp)
    · exact inSpace_comb _ R (fun r' hr => h r' (by simp [hr]))

/-! ## Forest certificate -/

/-- Peeling order: for each `t`, `ends[t]` is an end of bond `order[t]` that
no later bond `order[t']` touches. -/
def peelOk (bonds : List (Nat × Nat)) (order ends : List Nat) : Bool :=
  order.length == ends.length &&
    (List.range order.length).all fun t =>
      inc bonds order[t]! ends[t]! &&
        (List.range order.length).all fun t' => !decide (t < t') || !inc bonds order[t']! ends[t]!

/-- **A bond set in the cycle space that uses only peelable (forest) bonds is
empty.** -/
theorem peel_zero {bonds : List (Nat × Nat)} {order ends : List Nat} {y : V}
    (hp : peelOk bonds order ends = true) (hy : InSpace bonds y)
    (hsub : ∀ j, y j = true → j ∈ order) : y = zero := by
  classical
  simp only [peelOk, Bool.and_eq_true, beq_iff_eq, List.all_eq_true, List.mem_range,
    Bool.or_eq_true, Bool.not_eq_true', decide_eq_false_iff_not, Nat.not_lt] at hp
  obtain ⟨_, hp⟩ := hp
  funext j0
  cases hj0 : y j0 with
  | false => rfl
  | true =>
    exfalso
    let t0 := order.findIdx y
    have hlen : t0 < order.length :=
      List.findIdx_lt_length_of_exists ⟨j0, hsub j0 hj0, hj0⟩
    have ht0 : t0 < order.length ∧ y order[t0]! = true := by
      refine ⟨hlen, ?_⟩
      rw [getElem!_pos order t0 hlen]; exact List.findIdx_getElem (w := hlen)
    have hmin : ∀ t < t0, ¬ (t < order.length ∧ y order[t]! = true) := by
      intro t ht ⟨htl, hyt⟩
      rw [getElem!_pos order t htl] at hyt
      have h2 : y order[t] = false := List.not_of_lt_findIdx ht
      rw [h2] at hyt; exact absurd hyt (by decide)
    obtain ⟨hinc, hlater⟩ := hp t0 ht0.1
    let w := ends[t0]!
    have e_lt : order[t0]! < bonds.length := by
      apply Nat.lt_of_not_le
      intro hc
      have := hy.1 _ hc
      rw [ht0.2] at this; exact absurd this (by decide)
    have hpar : par bonds y w = true := by
      unfold par
      rw [List.range_eq_range']
      apply combB_single (fun j => inc bonds j w) bonds.length 0 order[t0]! y e_lt
      intro j hj
      simp only [Nat.zero_add]
      cases hyj : y j with
      | false =>
        simp only [Bool.false_and]
        symm; rw [beq_eq_false_iff_ne]
        intro hje; rw [hje, ht0.2] at hyj; exact absurd hyj (by decide)
      | true =>
        simp only [Bool.true_and]
        cases hi : inc bonds j w with
        | false =>
          symm; rw [beq_eq_false_iff_ne]
          intro hje; rw [← hje] at hinc
          have : inc bonds j w = true := hinc
          rw [hi] at this; exact absurd this (by decide)
        | true =>
          symm; rw [beq_iff_eq]
          obtain ⟨t, ht, he⟩ := List.mem_iff_getElem.mp (hsub j hyj)
          have he' : order[t]! = j := by rw [getElem!_pos order t ht, he]
          rcases Nat.lt_trichotomy t t0 with hlt | heq | hgt
          · exact absurd ⟨ht, by rw [he']; exact hyj⟩ (hmin t hlt)
          · rw [← he', heq]
          · have := hlater t ht
            rcases this with h1 | h2
            · omega
            · rw [he'] at h2; rw [h2] at hi; exact absurd hi (by decide)
    rw [hy.2 w] at hpar; exact absurd hpar (by decide)

/-! ## Restriction to the bonds outside the forest -/

/-- Coordinate `j` of the result is coordinate `K[j]` of `v`. -/
def restrict (K : List Nat) (v : V) : V := fun j =>
  match K[j]? with
  | some k => v k
  | none => false

theorem restrict_comb (K : List Nat) (x : Nat → Bool) (R : List V) :
    restrict K (comb x R) = comb x (R.map (restrict K)) := by
  funext j
  rw [comb_apply, List.map_map]
  unfold restrict
  cases hK : K[j]? with
  | none =>
    simp only
    symm
    apply combB_of_rows_zero
    intro a ha
    obtain ⟨b, _, rfl⟩ := List.mem_map.mp ha
    simp [hK]
  | some k =>
    simp only
    rw [comb_apply]
    congr 1
    apply List.map_congr_left
    intro b _
    simp [hK]

/-! ## Rings -/

/-- Consecutive atoms of a ring, including last to first. -/
def cycPairs (r : List Nat) : List (Nat × Nat) := r.zip (r.drop 1 ++ r.take 1)

/-- `r` lists the atoms of a simple cycle of the graph. -/
def IsRing (bonds : List (Nat × Nat)) (r : List Nat) : Prop :=
  3 ≤ r.length ∧ r.Nodup ∧ ∀ p ∈ cycPairs r, p ∈ bonds ∨ p.swap ∈ bonds

def checkRing (bonds : List (Nat × Nat)) (r : List Nat) : Bool :=
  decide (3 ≤ r.length) && decide r.Nodup &&
    (cycPairs r).all fun p => bonds.contains p || bonds.contains p.swap

theorem checkRing_sound {bonds : List (Nat × Nat)} {r : List Nat}
    (h : checkRing bonds r = true) : IsRing bonds r := by
  simp only [checkRing, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true,
    Bool.or_eq_true, List.contains_iff_mem] at h
  exact ⟨h.1.1, h.1.2, h.2⟩

/-- The bond set of a ring. -/
def ringVec (bonds : List (Nat × Nat)) (r : List Nat) : V := fun j =>
  match bonds[j]? with
  | some e => (cycPairs r).contains e || (cycPairs r).contains e.swap
  | none => false

/-- Executable test of `InSpace` (parity checked at every bond end). -/
def spaceOk (bonds : List (Nat × Nat)) (x : V) : Bool :=
  bonds.all fun e => !par bonds x e.1 && !par bonds x e.2

theorem inSpace_of_spaceOk {bonds : List (Nat × Nat)} {x : V}
    (hs : ∀ j, bonds.length ≤ j → x j = false) (h : spaceOk bonds x = true) :
    InSpace bonds x := by
  refine ⟨hs, fun v => ?_⟩
  simp only [spaceOk, List.all_eq_true, Bool.and_eq_true, Bool.not_eq_true'] at h
  by_cases hv : ∃ e ∈ bonds, e.1 = v ∨ e.2 = v
  · obtain ⟨e, he, h1 | h2⟩ := hv
    · rw [← h1]; exact (h e he).1
    · rw [← h2]; exact (h e he).2
  · unfold par
    apply combB_of_rows_zero
    intro a ha
    obtain ⟨j, _, rfl⟩ := List.mem_map.mp ha
    unfold inc
    cases hj : bonds[j]? with
    | none => rfl
    | some e =>
      have he : e ∈ bonds := List.mem_of_getElem? hj
      simp only [Bool.or_eq_false_iff, beq_eq_false_iff_ne]
      exact ⟨fun h => hv ⟨e, he, Or.inl h⟩, fun h => hv ⟨e, he, Or.inr h⟩⟩

theorem ringVec_support (bonds : List (Nat × Nat)) (r : List Nat) :
    ∀ j, bonds.length ≤ j → ringVec bonds r j = false := by
  intro j hj
  unfold ringVec
  rw [List.getElem?_eq_none hj]

/-! ## The basis check -/

/-- `P · Q` is the `k × k` identity. -/
def idOk (k : Nat) (P Q : List V) : Bool :=
  P.length == k && Q.length == k &&
    (List.range k).all fun i => (List.range k).all fun j => comb P[i]! Q j == unit i j

theorem comb_idOk {k : Nat} {P Q : List V} (h : idOk k P Q = true) (x : Nat → Bool) {j : Nat}
    (hj : j < k) : comb x (P.map fun a => comb a Q) j = x j := by
  simp only [idOk, Bool.and_eq_true, beq_iff_eq, List.all_eq_true, List.mem_range] at h
  obtain ⟨⟨hP, _⟩, hid⟩ := h
  rw [← comb_units x hj, comb_apply, comb_apply]
  congr 1
  apply List.ext_getElem
  · simp [hP]
  · intro i h1 h2
    simp only [List.length_map, List.length_range] at h2
    simp only [List.getElem_map, List.getElem_range]
    have := hid i h2 j hj
    rw [getElem!_pos P i (by omega)] at this
    exact this

/-- Only the empty selection of rows XORs to the empty set. -/
def Independent (R : List V) : Prop :=
  ∀ s : Nat → Bool, comb s R = zero → ∀ i < R.length, s i = false

def checkBasis (bonds : List (Nat × Nat)) (rings : List (List Nat))
    (order ends K : List Nat) (B : List V) : Bool :=
  let R := rings.map (ringVec bonds)
  let A := R.map (restrict K)
  rings.all (checkRing bonds) && R.all (spaceOk bonds) && peelOk bonds order ends &&
    (List.range bonds.length).all (fun j => K.contains j || order.contains j) &&
    rings.length == K.length && idOk K.length A B && idOk K.length B A

/-- **A ring set that passes the check is a cycle basis**: its rings are
simple cycles of the graph, their bond sets are in the cycle space and
independent, and every bond set in the cycle space is the XOR of some of
them. -/
theorem checkBasis_sound {bonds : List (Nat × Nat)} {rings : List (List Nat)}
    {order ends K : List Nat} {B : List V}
    (h : checkBasis bonds rings order ends K B = true) :
    (∀ r ∈ rings, IsRing bonds r) ∧
    (∀ x ∈ rings.map (ringVec bonds), InSpace bonds x) ∧
    Independent (rings.map (ringVec bonds)) ∧
    ∀ x, InSpace bonds x → ∃ s : Nat → Bool, comb s (rings.map (ringVec bonds)) = x := by
  simp only [checkBasis, Bool.and_eq_true, beq_iff_eq, List.all_eq_true] at h
  obtain ⟨⟨⟨⟨⟨⟨hrings, hspace⟩, hpeel⟩, hcover⟩, hcount⟩, hAB⟩, hBA⟩ := h
  have hR : ∀ x ∈ rings.map (ringVec bonds), InSpace bonds x := by
    intro x hx
    obtain ⟨r, _, rfl⟩ := List.mem_map.mp hx
    exact inSpace_of_spaceOk (ringVec_support bonds r) (hspace _ hx)
  refine ⟨fun r hr => checkRing_sound (hrings r hr), hR, ?_, ?_⟩
  · intro s hs i hi
    simp only [List.length_map] at hi
    have hA : comb s ((rings.map (ringVec bonds)).map (restrict K)) = zero := by
      rw [← restrict_comb, hs]; funext j; unfold restrict zero; cases K[j]? <;> rfl
    have := comb_idOk hAB s (j := i) (by omega)
    rw [← comb_assoc, hA] at this
    rw [← this]
    show comb (fun _ => false) B i = false
    rw [comb_zero]; rfl
  · intro x hx
    let R := rings.map (ringVec bonds)
    let s := comb (restrict K x) B
    refine ⟨s, ?_⟩
    have hsA : ∀ j < K.length, comb s (R.map (restrict K)) j = restrict K x j := by
      intro j hj
      show comb (comb (restrict K x) B) (R.map (restrict K)) j = _
      rw [comb_assoc]
      exact comb_idOk hBA _ hj
    have hy : InSpace bonds (vxor x (comb s R)) :=
      inSpace_vxor hx (inSpace_comb s R hR)
    have hzero := peel_zero hpeel hy (by
      intro j hj
      have hjm : j < bonds.length := by
        apply Nat.lt_of_not_le; intro hc; rw [hy.1 j hc] at hj; exact absurd hj (by decide)
      have hc := hcover j (List.mem_range.mpr hjm)
      simp only [Bool.or_eq_true, List.contains_iff_mem] at hc
      rcases hc with hk | ho
      · exfalso
        obtain ⟨t, ht, he⟩ := List.mem_iff_getElem.mp hk
        have h1 := hsA t ht
        rw [← restrict_comb] at h1
        unfold restrict at h1
        rw [List.getElem?_eq_getElem ht, he] at h1
        simp only at h1
        unfold vxor at hj
        rw [h1] at hj
        cases x j <;> simp at hj
      · exact ho)
    funext j
    have := congrFun hzero j
    unfold vxor zero at this
    cases hx' : x j <;> cases hc : comb s R j <;> simp_all

end Graph.CycleSpace
