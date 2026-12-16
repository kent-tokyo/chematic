/-!
# Atom-label screen

`PreparedQuery` also screens on atom labels. Each query atom has a label
`(mask, value)`: the bit fields (element, aromatic flag, charge, hydrogen
count, degree) its top-level conjunction pins, and their values. Each target
atom has a property word `p` with all fields filled in. For each feature
`f` in a fixed list of field masks, a query atom whose mask covers `f`
requires the key `(index of f, value &&& f)`; every target atom offers
`(index of f, p &&& f)` for every feature. A target lacking a required key
(after hashing to a bit) is rejected without a search.

A query atom is `Consistent` with a target atom when the pinned fields agree:
`p &&& mask = value &&& mask`. That is what the label must guarantee for
every atom pair a match uses; the differential check tests it on Rust.
`required_present`: if every query atom is consistent with some target atom
(in particular, with its image under any match), every required key is
offered. `bits_present` lifts this to any hash of the keys.
-/
namespace Graph.AtomScreen

/-- A query atom's label: pinned field mask and the pinned values. -/
abbrev Label := Nat × Nat

/-- Key: (feature index, masked value). -/
abbrev Key := Nat × Nat

def Consistent (q : Label) (p : Nat) : Prop := p &&& q.1 = q.2 &&& q.1

/-- Keys one query atom requires. -/
def reqOf (feats : List Nat) (q : Label) : List Key :=
  ((List.range feats.length).zip feats).filterMap fun (i, f) =>
    if q.1 &&& f = f then some (i, q.2 &&& f) else none

/-- Keys one target atom offers. -/
def offOf (feats : List Nat) (p : Nat) : List Key :=
  ((List.range feats.length).zip feats).map fun (i, f) => (i, p &&& f)

def required (feats : List Nat) (labels : List Label) : List Key := labels.flatMap (reqOf feats)

def offered (feats : List Nat) (props : List Nat) : List Key := props.flatMap (offOf feats)

theorem land_assoc' (a b c : Nat) : a &&& b &&& c = a &&& (b &&& c) :=
  Nat.eq_of_testBit_eq fun i => by simp [Nat.testBit_and, Bool.and_assoc]

theorem land_sub {p v m f : Nat} (hf : m &&& f = f) (h : p &&& m = v &&& m) :
    p &&& f = v &&& f := by
  rw [← hf, ← land_assoc', h, land_assoc']

theorem reqOf_offOf {feats : List Nat} {q : Label} {p : Nat} (h : Consistent q p) {k : Key}
    (hk : k ∈ reqOf feats q) : k ∈ offOf feats p := by
  simp only [reqOf, List.mem_filterMap] at hk
  obtain ⟨⟨i, f⟩, hmem, hk⟩ := hk
  split at hk
  · rename_i hf
    simp only [Option.some.injEq] at hk
    subst hk
    simp only [offOf, List.mem_map]
    exact ⟨(i, f), hmem, by rw [land_sub hf h]⟩
  · simp at hk

/-- **No false negative from the atom-label screen**: if every query atom is
consistent with some target atom, every key the query requires is offered by
the target. -/
theorem required_present {feats : List Nat} {labels : List Label} {props : List Nat}
    (h : ∀ q ∈ labels, ∃ p ∈ props, Consistent q p) :
    ∀ k ∈ required feats labels, k ∈ offered feats props := by
  intro k hk
  simp only [required, List.mem_flatMap] at hk
  obtain ⟨q, hq, hk⟩ := hk
  obtain ⟨p, hp, hc⟩ := h q hq
  exact List.mem_flatMap.mpr ⟨p, hp, reqOf_offOf hc hk⟩

/-- The same for the hashed bits, whatever the hash. -/
theorem bits_present {feats : List Nat} {labels : List Label} {props : List Nat}
    (bitOf : Key → Nat) (h : ∀ q ∈ labels, ∃ p ∈ props, Consistent q p) :
    ∀ b ∈ (required feats labels).map bitOf, b ∈ (offered feats props).map bitOf := by
  intro b hb
  obtain ⟨k, hk, rfl⟩ := List.mem_map.mp hb
  exact List.mem_map.mpr ⟨k, required_present h k hk, rfl⟩

/-! ## Executable side -/

/-- The feature masks Rust hashes (`FEATURE_MASKS`): aromatic flag, charge,
hydrogen count, degree, then each of those together with the element. -/
def features : List Nat :=
  [0x100, 0xff0000, 0xff000000, 0xff00000000,
   0xff ||| 0x100, 0xff ||| 0xff0000, 0xff ||| 0xff000000, 0xff ||| 0xff00000000]

/-- The Rust hash of a key to a bit in signature words 0..8. -/
def bitOf : Key → Nat
  | (i, v) =>
    let x := v.toUInt64 * 0x9e3779b97f4a7c15
    let r := (x >>> 23) ||| (x <<< 41)
    ((x ^^^ r ^^^ i.toUInt64 * 0x517cc1b727220a95) &&& 511).toNat

def requiredBits (labels : List Label) : List Nat := (required features labels).map bitOf
def offeredBits (props : List Nat) : List Nat := (offered features props).map bitOf

def consistent (q : Label) (p : Nat) : Bool := p &&& q.1 == q.2 &&& q.1

theorem consistent_iff {q : Label} {p : Nat} : consistent q p = true ↔ Consistent q p := by
  simp [consistent, Consistent]

end Graph.AtomScreen
