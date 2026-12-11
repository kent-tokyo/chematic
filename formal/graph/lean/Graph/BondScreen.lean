import Graph.Screen

/-!
# Bond and two-bond-path screen

Before searching, `PreparedQuery` turns the query into bits: one per bond
whose two atoms pin an element (unordered element pair), and one per
two-bond path `l - m - r` whose three atoms pin elements (middle element and
unordered end elements). A target lacking any of those bits is rejected
without a search. The target bits come from every bond and every pair of
distinct neighbour slots around every atom.

`required_present` proves that each key a simple query requires is among the
keys of every target the query embeds in, whatever the atom order or the
direction a path is read in; `bits_present` lifts this to any hash. The
executable `requiredBits` / `presentBits` reproduce the Rust hash, so a
harness can compare the bits Rust actually built with these.
-/
namespace Graph.BondScreen
open Graph.Screen

/-- Query graph: one SMARTS atom predicate per atom; bond types are ignored
because every query bond, whatever its type, needs some target bond. -/
structure QGraph where
  atoms : List Query
  bonds : List (Nat × Nat)

structure TGraph where
  atoms : List Atom
  bonds : List (Nat × Nat)

/-- Neighbour slots in the order Rust builds them: one entry per bond end. -/
def nbrs (bonds : List (Nat × Nat)) (v : Nat) : List Nat :=
  bonds.flatMap fun e => (if e.1 = v then [e.2] else []) ++ (if e.2 = v then [e.1] else [])

theorem mem_nbrs {bonds : List (Nat × Nat)} {v w : Nat} :
    w ∈ nbrs bonds v ↔ (v, w) ∈ bonds ∨ (w, v) ∈ bonds := by
  simp only [nbrs, List.mem_flatMap, List.mem_append]
  constructor
  · rintro ⟨⟨a, b⟩, he, h⟩
    by_cases ha : a = v <;> by_cases hb : b = v <;> simp_all
    all_goals first
      | (rcases h with rfl | rfl <;> simp_all)
      | (subst_vars; simp_all)
  · rintro (h | h)
    · exact ⟨(v, w), h, by simp⟩
    · exact ⟨(w, v), h, by simp⟩

/-- Pairs of distinct slots `i < j` of a list, as Rust's nested loop visits them. -/
def pairs : List Nat → List (Nat × Nat)
  | [] => []
  | x :: xs => xs.map (x, ·) ++ pairs xs

theorem pairs_cover {l : List Nat} {x y : Nat} (hx : x ∈ l) (hy : y ∈ l) (hne : x ≠ y) :
    (x, y) ∈ pairs l ∨ (y, x) ∈ pairs l := by
  induction l with
  | nil => simp at hx
  | cons z zs ih =>
    simp only [pairs, List.mem_append, List.mem_map, Prod.mk.injEq]
    simp only [List.mem_cons] at hx hy
    rcases hx with rfl | hx <;> rcases hy with rfl | hy
    · exact absurd rfl hne
    · exact Or.inl (Or.inl ⟨y, hy, rfl, rfl⟩)
    · exact Or.inr (Or.inl ⟨x, hx, rfl, rfl⟩)
    · rcases ih hx hy with h | h
      · exact Or.inl (Or.inr h)
      · exact Or.inr (Or.inr h)

theorem pairs_sound {l : List Nat} (hl : l.Nodup) {x y : Nat} (h : (x, y) ∈ pairs l) :
    x ∈ l ∧ y ∈ l ∧ x ≠ y := by
  induction l with
  | nil => simp [pairs] at h
  | cons z zs ih =>
    rw [List.nodup_cons] at hl
    simp only [pairs, List.mem_append, List.mem_map, Prod.mk.injEq] at h
    rcases h with ⟨w, hw, rfl, rfl⟩ | h
    · exact ⟨List.mem_cons_self, List.mem_cons_of_mem _ hw, fun he => hl.1 (he ▸ hw)⟩
    · obtain ⟨a, b, c⟩ := ih hl.2 h
      exact ⟨List.mem_cons_of_mem _ a, List.mem_cons_of_mem _ b, c⟩

inductive Key
  | bond (a b : Nat)
  | path (a m c : Nat)
  deriving DecidableEq, Repr

/-- Atomic number 0 (`*` in a target, `#0` in a query) never sets a bit. -/
def bondKey (a b : Nat) : Option Key :=
  if a = 0 ∨ b = 0 then none else some (.bond (min a b) (max a b))

def pathKey (a m c : Nat) : Option Key :=
  if a = 0 ∨ m = 0 ∨ c = 0 then none else some (.path (min a c) m (max a c))

theorem bondKey_comm (a b : Nat) : bondKey a b = bondKey b a := by
  unfold bondKey; by_cases ha : a = 0 <;> by_cases hb : b = 0 <;>
    simp [ha, hb, Nat.min_comm, Nat.max_comm]

theorem pathKey_comm (a m c : Nat) : pathKey a m c = pathKey c m a := by
  unfold pathKey; by_cases ha : a = 0 <;> by_cases hc : c = 0 <;>
    simp [ha, hc, Nat.min_comm, Nat.max_comm, or_comm]

/-- The element a query atom pins (`implied_atomic_number` in Rust). -/
def qz (Q : QGraph) (i : Nat) : Option Nat := Q.atoms[i]? >>= implied

/-- A target atom's atomic number (`effective_atomic_number`). -/
def tz (T : TGraph) (v : Nat) : Nat := (T.atoms[v]?.map (·.atomicNumber)).getD 0

def required (Q : QGraph) : List Key :=
  Q.bonds.filterMap (fun e => do bondKey (← qz Q e.1) (← qz Q e.2)) ++
  (List.range Q.atoms.length).flatMap fun m =>
    match qz Q m with
    | none => []
    | some zm => (pairs (nbrs Q.bonds m)).filterMap fun lr => do
        pathKey (← qz Q lr.1) zm (← qz Q lr.2)

def present (T : TGraph) : List Key :=
  T.bonds.filterMap (fun e => bondKey (tz T e.1) (tz T e.2)) ++
  (List.range T.atoms.length).flatMap fun m =>
    (pairs (nbrs T.bonds m)).filterMap fun lr => pathKey (tz T lr.1) (tz T m) (tz T lr.2)

/-- Non-induced substructure embedding: atoms satisfy their predicates, the
atom map is injective, and every query bond lands on a target bond. -/
structure IsEmbedding (Q : QGraph) (T : TGraph) (f : Nat → Nat) : Prop where
  atom : ∀ i q, Q.atoms[i]? = some q → ∃ a, T.atoms[f i]? = some a ∧ accepts a q = true
  inj : ∀ i j, i < Q.atoms.length → j < Q.atoms.length → f i = f j → i = j
  bond : ∀ u v, (u, v) ∈ Q.bonds → (f u, f v) ∈ T.bonds ∨ (f v, f u) ∈ T.bonds

/-- No atom lists the same neighbour twice: no parallel query bonds. This
hypothesis is needed: `C1N1` has two C–N bonds, requires an N–C–N path, and
still matches a target with a single C–N bond under the plain matcher. -/
def Simple (Q : QGraph) : Prop := ∀ v, v < Q.atoms.length → (nbrs Q.bonds v).Nodup

theorem qz_spec {Q : QGraph} {T : TGraph} {f : Nat → Nat} (h : IsEmbedding Q T f)
    {i z : Nat} (hq : qz Q i = some z) :
    i < Q.atoms.length ∧ f i < T.atoms.length ∧ tz T (f i) = z := by
  unfold qz at hq
  cases hqi : Q.atoms[i]? with
  | none => simp [hqi] at hq
  | some q =>
    simp only [hqi, Option.bind_eq_bind, Option.bind_some] at hq
    obtain ⟨a, ha, hacc⟩ := h.atom i q hqi
    refine ⟨(List.getElem?_eq_some_iff.mp hqi).1, (List.getElem?_eq_some_iff.mp ha).1, ?_⟩
    simp [tz, ha, implied_sound a q z hq hacc]

theorem nbr_image {Q : QGraph} {T : TGraph} {f : Nat → Nat} (h : IsEmbedding Q T f)
    {m l : Nat} (hl : l ∈ nbrs Q.bonds m) : f l ∈ nbrs T.bonds (f m) := by
  rw [mem_nbrs] at hl ⊢
  rcases hl with hl | hl
  · exact h.bond _ _ hl
  · exact (h.bond _ _ hl).symm

/-- **Soundness of the screen**: every key a simple query requires is present
in each target it embeds in. -/
theorem required_present {Q : QGraph} {T : TGraph} {f : Nat → Nat}
    (h : IsEmbedding Q T f) (hs : Simple Q) : ∀ k ∈ required Q, k ∈ present T := by
  intro k hk
  simp only [required, present, List.mem_append, List.mem_filterMap, List.mem_flatMap,
    List.mem_range] at hk ⊢
  rcases hk with ⟨⟨u, v⟩, he, hk⟩ | ⟨m, hm, hk⟩
  · left
    cases hu : qz Q u with
    | none => simp [hu] at hk
    | some a =>
      cases hv : qz Q v with
      | none => simp [hu, hv] at hk
      | some b =>
        simp only [hu, hv, Option.bind_eq_bind, Option.bind_some] at hk
        obtain ⟨-, -, ha⟩ := qz_spec h hu
        obtain ⟨-, -, hb⟩ := qz_spec h hv
        rcases h.bond u v he with ht | ht
        · exact ⟨_, ht, by simpa [ha, hb] using hk⟩
        · exact ⟨_, ht, by simpa [ha, hb, bondKey_comm] using hk⟩
  · right
    cases hzm : qz Q m with
    | none => simp [hzm] at hk
    | some zm =>
      simp only [hzm, List.mem_filterMap] at hk
      obtain ⟨⟨l, r⟩, hp, hk⟩ := hk
      cases hl : qz Q l with
      | none => simp [hl] at hk
      | some a =>
        cases hr : qz Q r with
        | none => simp [hl, hr] at hk
        | some c =>
          simp only [hl, hr, Option.bind_eq_bind, Option.bind_some] at hk
          obtain ⟨hml, -, hzm'⟩ := qz_spec h hzm
          obtain ⟨hli, -, ha⟩ := qz_spec h hl
          obtain ⟨hri, -, hc⟩ := qz_spec h hr
          obtain ⟨hlm, hrm, hne⟩ := pairs_sound (hs m hml) hp
          have hfne : f l ≠ f r := fun he => hne (h.inj l r hli hri he)
          have hfm : f m < T.atoms.length := (qz_spec h hzm).2.1
          refine ⟨f m, hfm, ?_⟩
          rcases pairs_cover (nbr_image h hlm) (nbr_image h hrm) hfne with hq | hq
          · exact ⟨_, hq, by simpa [ha, hc, hzm'] using hk⟩
          · exact ⟨_, hq, by simpa [ha, hc, hzm', pathKey_comm] using hk⟩

/-- The same for bits, whatever the hash: hash collisions can only add
target bits, never remove one the query needs. -/
theorem bits_present {Q : QGraph} {T : TGraph} {f : Nat → Nat}
    (h : IsEmbedding Q T f) (hs : Simple Q) (bit : Key → Nat) :
    ∀ b ∈ (required Q).map bit, b ∈ (present T).map bit := by
  intro b hb
  obtain ⟨k, hk, rfl⟩ := List.mem_map.mp hb
  exact List.mem_map.mpr ⟨k, required_present h hs k hk, rfl⟩

/-! ## Executable side -/

/-- `x * 0x9e3779b9` in `u32`, folded and masked to 9 bits, as in `prefilter.rs`. -/
def mix (x : UInt32) : Nat :=
  let k := x * 0x9e3779b9
  ((k ^^^ (k >>> 16)) &&& 511).toNat

/-- Bit index within signature words 8..24 (`query_bond_path_signature`):
bond bits are 0..511, path bits 512..1023. -/
def bitOf : Key → Nat
  | .bond a b => mix ((a.toUInt32 <<< 8) ||| b.toUInt32)
  | .path a m c => 512 + mix ((a.toUInt32 <<< 16) ||| (m.toUInt32 <<< 8) ||| c.toUInt32)

def requiredBits (Q : QGraph) : List Nat := (required Q).map bitOf
def presentBits (T : TGraph) : List Nat := (present T).map bitOf

instance (Q : QGraph) : Decidable (Simple Q) := by unfold Simple; exact inferInstance

/-- Checks a certificate `fs` (query atom `i` ↦ target atom `fs[i]`). -/
def checkEmbedding (Q : QGraph) (T : TGraph) (fs : List Nat) : Bool :=
  fs.length == Q.atoms.length && decide fs.Nodup &&
  (List.range Q.atoms.length).all (fun i =>
    match Q.atoms[i]?, T.atoms[fs.getD i 0]? with
    | some q, some a => accepts a q
    | _, _ => false) &&
  Q.bonds.all fun e =>
    T.bonds.contains (fs.getD e.1 0, fs.getD e.2 0) ||
      T.bonds.contains (fs.getD e.2 0, fs.getD e.1 0)

theorem checkEmbedding_sound {Q : QGraph} {T : TGraph} {fs : List Nat}
    (h : checkEmbedding Q T fs = true) : IsEmbedding Q T (fun i => fs.getD i 0) := by
  simp only [checkEmbedding, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq, List.all_eq_true,
    List.mem_range, Bool.or_eq_true, List.contains_iff_mem] at h
  obtain ⟨⟨⟨hlen, hnd⟩, hatoms⟩, hbonds⟩ := h
  refine ⟨?_, ?_, ?_⟩
  · intro i q hq
    have hi := (List.getElem?_eq_some_iff.mp hq).1
    have := hatoms i hi
    rw [hq] at this
    cases ht : T.atoms[fs.getD i 0]? with
    | none => rw [ht] at this; exact absurd this (by simp)
    | some a => rw [ht] at this; exact ⟨a, rfl, this⟩
  · intro i j hi hj he
    rw [← hlen] at hi hj
    simp only [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi,
      List.getElem?_eq_getElem hj, Option.getD_some] at he
    have hp := List.pairwise_iff_getElem.mp hnd
    rcases Nat.lt_trichotomy i j with hij | hij | hij
    · exact absurd he (hp i j hi hj hij)
    · exact hij
    · exact absurd he.symm (hp j i hj hi hij)
  · intro u v he
    exact hbonds (u, v) he
