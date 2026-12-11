import Graph.Screen

/-!
# SMARTS match with bond predicates on small graphs

A reference for "does this SMARTS query occur in this target": atom
predicates from `Graph.Screen`, and query bonds that are explicitly single
(`-`), double (`=`), any (`~`) or unspecified (written `CC`: single or
aromatic, as in Daylight and RDKit). Matching is non-induced: target bonds
between matched atoms that the query does not mention are allowed.

`matchRef` enumerates every injective atom assignment and checks it.
`matchRef_iff` proves that it answers `true` exactly when at least one
assignment satisfies every atom and bond condition, so a Rust matcher can be
compared with it as a ground truth on small inputs.
-/
namespace Graph.BondMatch
open Graph.Screen

inductive BondQ
  | single | double | any | unspecified
  deriving DecidableEq, Repr

/-- Target bond orders: 1 single, 2 double, 3 triple, 4 aromatic. -/
def bondAccepts : BondQ → Nat → Bool
  | .single, o => o == 1
  | .double, o => o == 2
  | .any, _ => true
  | .unspecified, o => o == 1 || o == 4

structure QGraph where
  atoms : List Query
  bonds : List (Nat × Nat × BondQ)

structure TGraph where
  atoms : List Atom
  bonds : List (Nat × Nat × Nat)

/-- Some target bond joins `x` and `y` (either orientation) and has an order
the query bond accepts. -/
def Joined (T : TGraph) (x y : Nat) (b : BondQ) : Prop :=
  ∃ t ∈ T.bonds, ((t.1 = x ∧ t.2.1 = y) ∨ (t.1 = y ∧ t.2.1 = x)) ∧ bondAccepts b t.2.2 = true

/-- `f[i]` is the target atom of query atom `i`. -/
def Valid (Q : QGraph) (T : TGraph) (f : List Nat) : Prop :=
  f.length = Q.atoms.length ∧ f.Nodup ∧
  (∀ i q, Q.atoms[i]? = some q → ∃ a, T.atoms[f.getD i 0]? = some a ∧ accepts a q = true) ∧
  ∀ e ∈ Q.bonds, Joined T (f.getD e.1 0) (f.getD e.2.1 0) e.2.2

/-- The specification: some assignment satisfies every condition. -/
def HasMatch (Q : QGraph) (T : TGraph) : Prop := ∃ f, Valid Q T f

/-- All injective lists of length `n` over `0..m-1`. -/
def injections : Nat → Nat → List (List Nat)
  | 0, _ => [[]]
  | n + 1, m => (injections n m).flatMap fun f =>
      ((List.range m).filter fun x => decide (x ∉ f)).map (· :: f)

theorem mem_injections {n m : Nat} {f : List Nat} :
    f ∈ injections n m ↔ f.length = n ∧ f.Nodup ∧ ∀ x ∈ f, x < m := by
  induction n generalizing f with
  | zero =>
    simp only [injections, List.mem_singleton]
    constructor
    · rintro rfl; simp
    · rintro ⟨h, -, -⟩; exact List.eq_nil_of_length_eq_zero h
  | succ n ih =>
    simp only [injections, List.mem_flatMap, List.mem_map, List.mem_filter, List.mem_range,
      decide_eq_true_eq]
    constructor
    · rintro ⟨g, hg, x, ⟨hx, hxg⟩, rfl⟩
      obtain ⟨hl, hn, hb⟩ := ih.mp hg
      refine ⟨by simp [hl], List.nodup_cons.mpr ⟨?_, hn⟩, ?_⟩
      · simpa using hxg
      · intro y hy
        rcases List.mem_cons.mp hy with rfl | hy
        · exact hx
        · exact hb y hy
    · rintro ⟨hl, hn, hb⟩
      cases f with
      | nil => simp at hl
      | cons x g =>
        rw [List.nodup_cons] at hn
        refine ⟨g, ih.mpr ⟨by simpa using hl, hn.2, fun y hy => hb y (List.mem_cons_of_mem _ hy)⟩,
          x, ⟨hb x List.mem_cons_self, by simpa using hn.1⟩, rfl⟩

def joined (T : TGraph) (x y : Nat) (b : BondQ) : Bool :=
  T.bonds.any fun t => ((t.1 == x && t.2.1 == y) || (t.1 == y && t.2.1 == x)) && bondAccepts b t.2.2

theorem joined_iff {T : TGraph} {x y : Nat} {b : BondQ} :
    joined T x y b = true ↔ Joined T x y b := by
  simp [joined, Joined]

def check (Q : QGraph) (T : TGraph) (f : List Nat) : Bool :=
  (List.range Q.atoms.length).all (fun i =>
    match Q.atoms[i]?, T.atoms[f.getD i 0]? with
    | some q, some a => accepts a q
    | _, _ => false) &&
  Q.bonds.all fun e => joined T (f.getD e.1 0) (f.getD e.2.1 0) e.2.2

/-- Executable reference: try every injective assignment. -/
def matchRef (Q : QGraph) (T : TGraph) : Bool :=
  (injections Q.atoms.length T.atoms.length).any (check Q T)

theorem check_atoms_iff {Q : QGraph} {T : TGraph} {f : List Nat} :
    ((List.range Q.atoms.length).all fun i =>
      match Q.atoms[i]?, T.atoms[f.getD i 0]? with
      | some q, some a => accepts a q
      | _, _ => false) = true ↔
    ∀ i q, Q.atoms[i]? = some q → ∃ a, T.atoms[f.getD i 0]? = some a ∧ accepts a q = true := by
  simp only [List.all_eq_true, List.mem_range]
  constructor
  · intro h i q hq
    have := h i (List.getElem?_eq_some_iff.mp hq).1
    rw [hq] at this
    cases ht : T.atoms[f.getD i 0]? with
    | none => rw [ht] at this; exact absurd this (by simp)
    | some a => rw [ht] at this; exact ⟨a, rfl, this⟩
  · intro h i hi
    have hq : Q.atoms[i]? = some Q.atoms[i] := List.getElem?_eq_getElem hi
    obtain ⟨a, ha, hacc⟩ := h i _ hq
    rw [hq, ha]; exact hacc

theorem in_range {Q : QGraph} {T : TGraph} {f : List Nat} (hv : Valid Q T f) :
    ∀ x ∈ f, x < T.atoms.length := by
  obtain ⟨hl, -, ha, -⟩ := hv
  intro x hx
  obtain ⟨i, hi, rfl⟩ := List.getElem_of_mem hx
  have hq : Q.atoms[i]? = some Q.atoms[i] := List.getElem?_eq_getElem (hl ▸ hi)
  obtain ⟨a, h, -⟩ := ha i _ hq
  rw [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi, Option.getD_some] at h
  exact (List.getElem?_eq_some_iff.mp h).1

/-- **The reference decides the specification.** -/
theorem matchRef_iff (Q : QGraph) (T : TGraph) : matchRef Q T = true ↔ HasMatch Q T := by
  simp only [matchRef, List.any_eq_true, mem_injections, HasMatch]
  constructor
  · rintro ⟨f, ⟨hl, hn, -⟩, hc⟩
    simp only [check, Bool.and_eq_true] at hc
    rw [check_atoms_iff] at hc
    simp only [List.all_eq_true, joined_iff] at hc
    exact ⟨f, hl, hn, hc.1, hc.2⟩
  · rintro ⟨f, hv⟩
    refine ⟨f, ⟨hv.1, hv.2.1, in_range hv⟩, ?_⟩
    simp only [check, Bool.and_eq_true]
    rw [check_atoms_iff]
    simp only [List.all_eq_true, joined_iff]
    exact ⟨hv.2.2.1, hv.2.2.2⟩

end Graph.BondMatch
