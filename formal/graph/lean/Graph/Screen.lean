namespace Graph.Screen

structure Atom where
  atomicNumber : Nat
  aromatic : Bool

/-- The element projection of SMARTS. Aromaticity is one example of a
predicate that can be evaluated without implying any particular element. -/
inductive Query
  | number (z : Nat)
  | aromatic (value : Bool)
  | wildcard
  | and (left right : Query)
  | or (left right : Query)
  | not (inner : Query)

def accepts (atom : Atom) : Query → Bool
  | .number z => atom.atomicNumber == z
  | .aromatic b => atom.aromatic == b
  | .wildcard => true
  | .and l r => accepts atom l && accepts atom r
  | .or l r => accepts atom l || accepts atom r
  | .not q => !accepts atom q

def implied : Query → Option Nat
  | .number z => some z
  | .and l r => (implied l).or (implied r)
  | .or l r => match implied l, implied r with
    | some x, some y => if x == y then some x else none
    | _, _ => none
  | _ => none

theorem implied_sound (atom : Atom) (q : Query) (z : Nat)
    (hi : implied q = some z) (hm : accepts atom q = true) :
    atom.atomicNumber = z := by
  induction q with
  | number n => simp_all [implied, accepts]
  | aromatic | wildcard | not => simp [implied] at hi
  | and l r hl hr =>
    obtain ⟨hml, hmr⟩ := Bool.and_eq_true_iff.mp hm
    cases h : implied l with
    | none => exact hr (by simpa [implied, h] using hi) hmr
    | some n => exact hl (by simpa [implied, h] using hi) hml
  | or l r hl hr =>
    cases hₗ : implied l <;> cases hᵣ : implied r <;> simp [implied, hₗ, hᵣ] at hi
    rcases hi with ⟨rfl, rfl⟩
    simp only [accepts, Bool.or_eq_true] at hm
    rcases hm with hm | hm
    · exact hl hₗ hm
    · exact hr hᵣ hm

/-- An injective assignment. The selected target atom is consumed before
matching the remaining query atoms. Bond conditions can only restrict this. -/
inductive Fits : List Query → List Atom → Prop
  | nil (target) : Fits [] target
  | cons {q qs before atom after} :
      accepts atom q = true → Fits qs (before ++ after) →
      Fits (q :: qs) (before ++ atom :: after)

def need (z : Nat) (qs : List Query) : Nat :=
  qs.countP fun q => implied q == some z

def available (z : Nat) (atoms : List Atom) : Nat :=
  atoms.countP fun atom => atom.atomicNumber == z

theorem size_sound {qs : List Query} {atoms : List Atom} (h : Fits qs atoms) :
    qs.length ≤ atoms.length := by
  induction h with
  | nil => simp
  | cons _ _ ih => simp only [List.length_cons, List.length_append] at *; omega

theorem counts_sound {qs : List Query} {atoms : List Atom} (h : Fits qs atoms) (z : Nat) :
    need z qs ≤ available z atoms := by
  induction h with
  | nil => simp [need]
  | @cons q _ before atom after hm _ ih =>
    by_cases hz : implied q = some z
    · have hn := implied_sound atom q z hz hm
      simp [need, available, List.countP_append, hz, hn] at ih ⊢
      omega
    · cases hn : (atom.atomicNumber == z) <;>
        simp [need, available, List.countP_append, hz, hn] at ih ⊢ <;> omega

/-- The finite count screen only checks elements implied by query atoms. -/
def passes (qs : List Query) (atoms : List Atom) : Bool :=
  !qs.isEmpty && (qs.length ≤ atoms.length) &&
    (qs.filterMap implied).all fun z => need z qs ≤ available z atoms

theorem passes_of_fits {qs : List Query} {atoms : List Atom}
    (hne : qs ≠ []) (h : Fits qs atoms) : passes qs atoms = true := by
  simp [passes, hne, size_sound h, List.all_eq_true, counts_sound h]
  intro q _
  cases implied q <;> rfl


/-- All ways to remove one atom and retain the order of the others. -/
def picks : List Atom → List (Atom × List Atom)
  | [] => []
  | a :: rest => (a, rest) :: (picks rest).map fun (b, tail) => (b, a :: tail)

theorem mem_picks (a : Atom) (rest atoms : List Atom) :
    (a, rest) ∈ picks atoms ↔
      ∃ before after, atoms = before ++ a :: after ∧ rest = before ++ after := by
  induction atoms generalizing rest with
  | nil => constructor
           · simp [picks]
           · rintro ⟨before, after, h, _⟩; cases before <;> simp at h
  | cons b tail ih =>
    simp only [picks, List.mem_cons, List.mem_map]
    constructor
    · rintro (he | ⟨⟨c, remaining⟩, hh, he⟩)
      · exact ⟨[], tail, by cases he; rfl, by cases he; rfl⟩
      · cases he
        obtain ⟨before, after, he, rfl⟩ := (ih _).mp hh
        exact ⟨b :: before, after, congrArg (b :: ·) he, rfl⟩
    · rintro ⟨before, after, h, rfl⟩
      cases before with
      | nil => left; cases h; rfl
      | cons c before =>
        simp only [List.cons_append, List.cons.injEq] at h
        obtain ⟨rfl, ht⟩ := h
        exact Or.inr ⟨(a, before ++ after), (ih _).mpr ⟨before, after, ht, rfl⟩, rfl⟩

def matchAtoms : List Query → List Atom → Bool
  | [], _ => true
  | q :: qs, atoms => (picks atoms).any fun (a, rest) => accepts a q && matchAtoms qs rest

theorem matchAtoms_iff (qs : List Query) (atoms : List Atom) :
    matchAtoms qs atoms = true ↔ Fits qs atoms := by
  induction qs generalizing atoms with
  | nil => exact ⟨fun _ => .nil _, fun _ => rfl⟩
  | cons q qs ih =>
    simp only [matchAtoms, List.any_eq_true, Bool.and_eq_true, ih]
    constructor
    · rintro ⟨⟨a, rest⟩, h, ha, hm⟩
      obtain ⟨before, after, rfl, rfl⟩ := (mem_picks a rest atoms).mp h
      exact .cons ha hm
    · intro h
      cases h with
      | @cons _ _ before a after ha hm =>
        exact ⟨(a, before ++ after), (mem_picks ..).mpr ⟨before, after, rfl, rfl⟩, ha, hm⟩

end Graph.Screen
