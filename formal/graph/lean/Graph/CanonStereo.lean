import Graph.Canon
/-!
# Canonical SMILES with tetrahedral stereo

A tetrahedral center is `(atom, frame, tag)`: the frame lists the atom's
ligands in the order the chirality tag refers to (an implicit hydrogen is
written as the center atom itself), and `tag` is `true` for `@@`. Two
frames of the same center describe the same configuration exactly when they
are permutations of each other and `tag xor parity(frame)` agrees
(`parity` = number of inversions mod 2): swapping two ligands flips the
parity, and so does flipping `@`/`@@`.

`StereoIso cG cH f` says every center of `G` is carried by `f` to a center
of `H` with the same configuration, and both have as many centers.
`checkStereo` is the executable check (`checkStereo_sound`).

The work is in `stereo_trans`: configurations compose along isomorphisms.
Relabelling a frame by an injective map changes its parity by the number of
ligand pairs whose order the map reverses (`inv_map`), and that number does
not depend on the order the frame lists them in (`flips_perm`).
`sameCanonStereo_iso` is the stereo version of `Canon.sameCanon_iso`: if two
molecules' canonical SMILES parse to the same `P` and both certificates pass,
including stereo, the molecules are isomorphic with every tetrahedral
configuration kept.
-/
namespace Graph.CanonStereo
open Graph.Canon

/-- `(atom, frame, tag)`; `tag = true` is `@@`. -/
abbrev Center := Nat × List Nat × Bool

/-- Number of inversions: pairs `i < j` with `l[i] > l[j]`. -/
def inv : List Nat → Nat
  | [] => 0
  | x :: l => l.countP (· < x) + inv l

/-- `g` reverses the order of `x` and `y`. -/
def flip (g : Nat → Nat) (x y : Nat) : Bool := decide (x < y) != decide (g x < g y)

/-- Number of pairs of list entries whose order `g` reverses. -/
def flips (g : Nat → Nat) : List Nat → Nat
  | [] => 0
  | x :: l => l.countP (flip g x) + flips g l

/-- The configuration class of a frame with a tag. -/
def orient (L : List Nat) (t : Bool) : Bool := xor t (inv L % 2 == 1)

def lookup (cs : List Center) (a : Nat) : Option (List Nat × Bool) :=
  (cs.find? (·.1 == a)).map (·.2)

def InjOn (g : Nat → Nat) (A : List Nat) : Prop := ∀ x ∈ A, ∀ y ∈ A, g x = g y → x = y

/-- Every center of `G` maps to a center of `H` with the same configuration. -/
structure StereoIso (cG cH : List Center) (f : Nat → Nat) : Prop where
  len : cG.length = cH.length
  map : ∀ c ∈ cG, ∃ L t, lookup cH (f c.1) = some (L, t) ∧ (c.2.1.map f).Perm L ∧
    orient (c.2.1.map f) c.2.2 = orient L t

/-- Frames are duplicate-free and name atoms `< n`. -/
def WF (cs : List Center) (n : Nat) : Prop := ∀ c ∈ cs, c.2.1.Nodup ∧ ∀ x ∈ c.2.1, x < n

/-! ## Counting lemmas -/

theorem countP_xor {α} (l : List α) (p q : α → Bool) :
    l.countP (fun y => p y != q y) % 2 = (l.countP p + l.countP q) % 2 := by
  induction l with
  | nil => rfl
  | cons a l ih =>
    simp only [List.countP_cons]
    cases hp : p a <;> cases hq : q a <;> simp <;> omega

theorem lt_map_eq {g : Nat → Nat} {x y : Nat} (hne : y ≠ x) (hg : g y ≠ g x) :
    decide (g y < g x) = (decide (y < x) != flip g x y) := by
  simp only [flip]
  by_cases h1 : y < x <;> by_cases h2 : g y < g x <;> by_cases h3 : x < y <;>
    by_cases h4 : g x < g y <;> simp [h1, h2, h3, h4] <;> omega

/-- Relabelling changes the parity by the number of reversed pairs. -/
theorem inv_map (g : Nat → Nat) : ∀ (A : List Nat), A.Nodup → InjOn g A →
    inv (A.map g) % 2 = (inv A + flips g A) % 2
  | [], _, _ => rfl
  | x :: l, hn, hi => by
    have hx : x ∉ l := (List.nodup_cons.mp hn).1
    have hl : l.Nodup := (List.nodup_cons.mp hn).2
    have hil : InjOn g l := fun a ha b hb h =>
      hi a (List.mem_cons_of_mem _ ha) b (List.mem_cons_of_mem _ hb) h
    have ih := inv_map g l hl hil
    have hc : (l.map g).countP (· < g x) = l.countP (fun y => decide (y < x) != flip g x y) := by
      rw [List.countP_map]
      apply List.countP_congr
      intro y hy
      have hne : y ≠ x := fun h => hx (h ▸ hy)
      have hg : g y ≠ g x := fun h =>
        hne (hi y (List.mem_cons_of_mem _ hy) x (List.mem_cons_self ..) h)
      simp only [Function.comp, ← lt_map_eq hne hg]
    have hx2 := countP_xor l (fun y => decide (y < x)) (flip g x)
    simp only [List.map_cons, inv, flips]
    rw [hc]
    omega

theorem flip_symm {g : Nat → Nat} {x y : Nat} (hne : x ≠ y) (hg : g x ≠ g y) :
    flip g x y = flip g y x := by
  simp only [flip]
  by_cases h1 : x < y <;> by_cases h2 : g x < g y <;> by_cases h3 : y < x <;>
    by_cases h4 : g y < g x <;> simp [h1, h2, h3, h4] <;> omega

/-- The number of reversed pairs does not depend on the listing order. -/
theorem flips_perm (g : Nat → Nat) {A B : List Nat} (hp : A.Perm B) :
    A.Nodup → InjOn g A → flips g A = flips g B := by
  induction hp with
  | nil => intro _ _; rfl
  | cons x hp ih =>
    intro hn hi
    simp only [flips]
    rw [hp.countP_eq, ih (List.nodup_cons.mp hn).2
      (fun a ha b hb h => hi a (List.mem_cons_of_mem _ ha) b (List.mem_cons_of_mem _ hb) h)]
  | swap x y l =>
    intro hn hi
    simp only [flips, List.countP_cons]
    have hxy : y ≠ x := fun h => by simp [h] at hn
    have hg : g y ≠ g x := fun h => hxy (hi y (by simp) x (by simp) h)
    rw [flip_symm hxy hg]
    omega
  | trans h1 h2 ih1 ih2 =>
    intro hn hi
    have hn' := h1.nodup_iff.mp hn
    rw [ih1 hn hi, ih2 hn' fun a ha b hb h =>
      hi a (h1.mem_iff.mpr ha) b (h1.mem_iff.mpr hb) h]

/-! ## Composition -/

theorem lookup_mem {cs : List Center} {a : Nat} {L : List Nat} {t : Bool}
    (h : lookup cs a = some (L, t)) : (a, L, t) ∈ cs := by
  simp only [lookup, Option.map_eq_some_iff] at h
  obtain ⟨⟨c1, c2⟩, hc, hc2⟩ := h
  simp only at hc2
  subst hc2
  have hmem := List.mem_of_find?_eq_some hc
  have ha := List.find?_some hc
  simp only [beq_iff_eq] at ha
  subst ha
  exact hmem

theorem par_shift {a ag fa : Nat} (h : ag % 2 = (a + fa) % 2) :
    (ag % 2 == 1) = xor (a % 2 == 1) (fa % 2 == 1) := by
  rw [show ag % 2 = (a % 2 + fa % 2) % 2 by omega]
  rcases Nat.mod_two_eq_zero_or_one a with ha | ha <;>
    rcases Nat.mod_two_eq_zero_or_one fa with hf | hf <;> simp [ha, hf]

/-- **Stereo configurations compose along isomorphisms.** -/
theorem stereo_trans {H K : LGraph} {cG cH cK : List Center} {f g : Nat → Nat}
    (iso2 : IsIso H K g) (wfH : WF cH H.atoms.length)
    (s1 : StereoIso cG cH f) (s2 : StereoIso cH cK g) : StereoIso cG cK (g ∘ f) := by
  refine ⟨s1.len.trans s2.len, fun c hc => ?_⟩
  obtain ⟨L, t, hl, hperm, hor⟩ := s1.map c hc
  have hmemH := lookup_mem hl
  obtain ⟨L2, t2, hl2, hperm2, hor2⟩ := s2.map _ hmemH
  obtain ⟨hnodup, hlt⟩ := wfH _ hmemH
  have hinjL : InjOn g L := fun a ha b hb h =>
    iso2.inj a (hlt a ha) b (hlt b hb) h
  have hnodupF : (c.2.1.map f).Nodup := hperm.nodup_iff.mpr hnodup
  have hinjF : InjOn g (c.2.1.map f) := fun a ha b hb h =>
    hinjL a (hperm.mem_iff.mp ha) b (hperm.mem_iff.mp hb) h
  refine ⟨L2, t2, by simpa using hl2, ?_, ?_⟩
  · rw [← List.map_map]
    exact (hperm.map g).trans hperm2
  · have e1 := par_shift (inv_map g _ hnodupF hinjF)
    have e2 := par_shift (inv_map g _ hnodup hinjL)
    have e3 := flips_perm g hperm hnodupF hinjF
    rw [← List.map_map]
    simp only [orient] at hor hor2 ⊢
    rw [← hor2, e1, e2, e3, ← Bool.xor_assoc, ← Bool.xor_assoc, hor]

/-! ## Executable check -/

def checkStereo (cG cH : List Center) (f : Nat → Nat) (nH : Nat) : Bool :=
  cG.length == cH.length &&
    cH.all (fun c => decide c.2.1.Nodup && c.2.1.all (· < nH)) &&
    cG.all fun c => match lookup cH (f c.1) with
      | some (L, t) => decide ((c.2.1.map f).Perm L) && orient (c.2.1.map f) c.2.2 == orient L t
      | none => false

theorem checkStereo_sound {cG cH : List Center} {f : Nat → Nat} {nH : Nat}
    (h : checkStereo cG cH f nH = true) : StereoIso cG cH f ∧ WF cH nH := by
  simp only [checkStereo, Bool.and_eq_true, beq_iff_eq, List.all_eq_true,
    decide_eq_true_eq] at h
  obtain ⟨⟨hlen, hwf⟩, hmap⟩ := h
  refine ⟨⟨hlen, fun c hc => ?_⟩, fun c hc => ⟨(hwf c hc).1, fun x hx => by
    simpa using (hwf c hc).2 x hx⟩⟩
  have := hmap c hc
  split at this
  · rename_i L t hl
    simp only [Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at this
    exact ⟨L, t, hl, this.1, this.2⟩
  · simp at this

/-- **Same canonical graph, same molecule, same tetrahedral stereo.** -/
theorem sameCanonStereo_iso {G H P : LGraph} {cG cH cP : List Center} {f g : Nat → Nat}
    (hG : checkIso G P f = true) (hH : checkIso P H g = true)
    (sG : checkStereo cG cP f P.atoms.length = true)
    (sH : checkStereo cP cH g H.atoms.length = true) :
    IsIso G H (g ∘ f) ∧ StereoIso cG cH (g ∘ f) := by
  have i2 := checkIso_sound hH
  obtain ⟨s1, wfP⟩ := checkStereo_sound sG
  obtain ⟨s2, _⟩ := checkStereo_sound sH
  exact ⟨sameCanon_iso hG hH, stereo_trans i2 wfP s1 s2⟩

end Graph.CanonStereo
