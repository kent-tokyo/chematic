import Graph.Embed

/-!
A reference search for the default two-input MCS objective. Each entry of a
correspondence either skips a left atom or pairs it with one right atom.
All matching bonds under a correspondence can be kept: adding edges preserves
connectivity and can only improve the atom-first, bond-second objective.
-/

namespace Graph.Maximum

/-- All length-`n` lists whose entries are drawn from `choices`. -/
def assignments (choices : List α) : Nat → List (List α)
  | 0 => [[]]
  | n + 1 => (assignments choices n).flatMap fun tail => choices.map (· :: tail)

theorem mem_assignments (choices : List α) (n : Nat) (f : List α) :
    f ∈ assignments choices n ↔ f.length = n ∧ ∀ x ∈ f, x ∈ choices := by
  induction n generalizing f with
  | zero => cases f <;> simp [assignments]
  | succ n ih =>
    cases f with
    | nil => simp [assignments]
    | cons x xs =>
      simp [assignments, List.mem_flatMap, List.mem_map, ih, and_assoc, and_left_comm,
        and_comm]

/-- All sublists, used to enumerate cuts of the selected atoms. -/
def subsets : List α → List (List α)
  | [] => [[]]
  | x :: xs => let rest := subsets xs; rest ++ rest.map (x :: ·)

theorem mem_subsets {xs ys : List α} : ys ∈ subsets xs ↔ ys.Sublist xs := by
  induction xs generalizing ys with
  | nil => simp [subsets]
  | cons x xs ih =>
    constructor
    · intro h
      rcases List.mem_append.mp h with h | h
      · exact (ih.mp h).cons x
      · obtain ⟨zs, hz, rfl⟩ := List.mem_map.mp h
        exact (ih.mp hz).cons₂ x
    · intro h
      cases h with
      | cons _ h => exact List.mem_append_left _ (ih.mpr h)
      | cons₂ _ h => exact List.mem_append_right _ (List.mem_map.mpr ⟨_, ih.mpr h, rfl⟩)

abbrev Edge := Nat × Nat × Nat

/-- Connectivity by cuts. The empty correspondence models the empty result. -/
def Connected (vertices : List Nat) (edges : List Edge) : Prop :=
  ∀ cut : List Nat, cut.Sublist vertices → cut ≠ [] →
    (∃ v ∈ vertices, v ∉ cut) →
    ∃ e ∈ edges, (e.1 ∈ cut) ≠ (e.2.1 ∈ cut)

def connected (vertices : List Nat) (edges : List Edge) : Bool :=
  (subsets vertices).all fun cut =>
    cut.isEmpty || vertices.all cut.contains ||
      edges.any fun e => cut.contains e.1 != cut.contains e.2.1

private theorem crosses_iff (cut : List Nat) (u v : Nat) :
    cut.contains u ≠ cut.contains v ↔ (u ∈ cut) ≠ (v ∈ cut) := by
  by_cases hu : u ∈ cut <;> by_cases hv : v ∈ cut <;>
    simp_all [List.contains_eq_mem]

theorem connected_iff (vertices : List Nat) (edges : List Edge) :
    connected vertices edges = true ↔ Connected vertices edges := by
  classical
  simp only [connected, List.all_eq_true, mem_subsets, Bool.or_eq_true, List.isEmpty_iff,
    List.contains_iff_mem, List.any_eq_true, bne_iff_ne, crosses_iff]
  unfold Connected
  constructor
  · intro h cut hsub hne ⟨v, hv, hout⟩
    rcases h cut hsub with (he | he) | he
    · exact (hne he).elim
    · exact (hout (he v hv)).elim
    · exact he
  · intro h cut hsub
    by_cases he : cut = []
    · exact Or.inl (Or.inl he)
    by_cases hall : ∀ v ∈ vertices, v ∈ cut
    · exact Or.inl (Or.inr hall)
    · have hout : ∃ v ∈ vertices, v ∉ cut := by
        by_cases hn : ∃ v ∈ vertices, v ∉ cut
        · exact hn
        · exact False.elim (hall fun v hv => Classical.byContradiction fun hv' => hn ⟨v, hv, hv'⟩)
      exact Or.inr (h cut hsub he hout)

theorem connected_mono {vertices : List Nat} {fewer more : List Edge}
    (h : Connected vertices fewer) (hs : fewer.Sublist more) : Connected vertices more := by
  intro cut hc hn hv
  obtain ⟨e, he, hx⟩ := h cut hc hn hv
  exact ⟨e, hs.subset he, hx⟩

def selected (f : List (Option Nat)) : List Nat :=
  (List.range f.length).filter fun u => (f[u]?.join).isSome

def commonEdges (left right : LGraph) (f : List (Option Nat)) : List Edge :=
  left.bonds.filter fun (u, v, k) =>
    match f[u]?.join, f[v]?.join with
    | some x, some y => right.bonds.any fun e => joins x y e && e.2.2 == k
    | _, _ => false

theorem mem_commonEdges (left right : LGraph) (f : List (Option Nat)) (u v k : Nat) :
    (u, v, k) ∈ commonEdges left right f ↔
      (u, v, k) ∈ left.bonds ∧ ∃ x y, f[u]?.join = some x ∧ f[v]?.join = some y ∧
        ∃ e ∈ right.bonds, joins x y e = true ∧ e.2.2 = k := by
  cases hu : f[u]?.join <;> cases hv : f[v]?.join <;>
    simp [commonEdges, List.mem_filter, List.any_eq_true, hu, hv]

def choices (right : LGraph) : List (Option Nat) :=
  none :: (List.range right.atoms.length).map some

def labelsAgree (left right : LGraph) (f : List (Option Nat)) : Bool :=
  (selected f).all fun u => match f[u]?.join with
    | some v => left.atoms[u]? == right.atoms[v]?
    | none => false

/-- Use a base larger than any possible bond count to encode lexicographic order. -/
def score (left : LGraph) (atoms bonds : Nat) : Nat :=
  atoms * (left.bonds.length + 1) + bonds

def candidates (left right : LGraph) : List (List (Option Nat)) :=
  (assignments (choices right) left.atoms.length).filter fun f =>
    nodupB (f.filterMap id) && labelsAgree left right f &&
      connected (selected f) (commonEdges left right f)

def candidateScore (left right : LGraph) (f : List (Option Nat)) : Nat :=
  score left (selected f).length (commonEdges left right f).length

def bestScore (left right : LGraph) : Nat :=
  ((candidates left right).map (candidateScore left right)).foldr max 0

theorem foldMax_ge {xs : List Nat} {n : Nat} (h : n ∈ xs) : n ≤ xs.foldr max 0 := by
  induction xs with
  | nil => simp at h
  | cons x xs ih =>
    rcases List.mem_cons.mp h with rfl | h
    · exact Nat.le_max_left _ _
    · exact Nat.le_trans (ih h) (Nat.le_max_right _ _)

theorem foldMax_mem_or_zero (xs : List Nat) : xs.foldr max 0 ∈ xs ∨ xs.foldr max 0 = 0 := by
  induction xs with
  | nil => exact Or.inr rfl
  | cons x xs ih =>
    simp only [List.foldr_cons]
    by_cases h : xs.foldr max 0 ≤ x
    · exact Or.inl (by rw [Nat.max_eq_left h]; simp)
    · rw [Nat.max_eq_right (Nat.le_of_not_ge h)]
      exact ih.imp (List.mem_cons_of_mem x) id

/-- The computed maximum is attained, or it is the score of the empty result. -/
theorem best_attained (left right : LGraph) :
    (∃ f ∈ candidates left right, bestScore left right = candidateScore left right f) ∨
      bestScore left right = 0 := by
  simpa [bestScore, eq_comm] using
    foldMax_mem_or_zero ((candidates left right).map (candidateScore left right))

/-- Every valid connected subgraph represented by a correspondence is covered,
even if it uses only some of the bonds that the correspondence can preserve. -/
theorem best_ge_subgraph (left right : LGraph) (f : List (Option Nat)) (edges : List Edge)
    (hlen : f.length = left.atoms.length)
    (hrange : ∀ x ∈ f, x ∈ choices right)
    (hinj : (f.filterMap id).Nodup)
    (hlabels : labelsAgree left right f = true)
    (hsub : edges.Sublist (commonEdges left right f))
    (hconn : Connected (selected f) edges) :
    score left (selected f).length edges.length ≤ bestScore left right := by
  have hf : f ∈ candidates left right := by
    simpa [candidates, mem_assignments, hlen, nodupB_iff, hinj, hlabels,
      (connected_iff _ _).mpr (connected_mono hconn hsub)] using hrange
  have hs := foldMax_ge (List.mem_map.mpr ⟨f, hf, rfl⟩ :
    candidateScore left right f ∈ (candidates left right).map (candidateScore left right))
  exact Nat.le_trans (Nat.add_le_add_left hsub.length_le _) hs

def optimum (left right : LGraph) : Nat × Nat :=
  let base := left.bonds.length + 1
  let best := bestScore left right
  (best / base, best % base)

theorem decode_candidateScore (left right : LGraph) (f : List (Option Nat)) :
    let base := left.bonds.length + 1
    let s := candidateScore left right f
    (s / base, s % base) = ((selected f).length, (commonEdges left right f).length) := by
  have hb : (commonEdges left right f).length < left.bonds.length + 1 :=
    Nat.lt_succ_of_le (List.length_filter_le _ _)
  simp [candidateScore, score, Nat.mul_comm (selected f).length, Nat.mul_add_div,
    Nat.div_eq_of_lt hb, Nat.mod_eq_of_lt hb]

theorem optimum_attained (left right : LGraph) :
    (∃ f ∈ candidates left right,
      optimum left right = ((selected f).length, (commonEdges left right f).length)) ∨
      optimum left right = (0, 0) := by
  rcases best_attained left right with ⟨f, hf, hs⟩ | hz
  · exact Or.inl ⟨f, hf, by simpa [optimum, hs] using decode_candidateScore left right f⟩
  · exact Or.inr (by simp [optimum, hz])

/-! ## Bond-first objective

The same candidates ranked by common bonds first, then atoms (RDKit
`FindMCS` default, `McsObjective::BondCount`). Keeping every common bond of
a correspondence is again optimal, since it keeps connectivity. -/

def bondScore (left : LGraph) (atoms bonds : Nat) : Nat :=
  bonds * (left.atoms.length + 1) + atoms

def candidateBondScore (left right : LGraph) (f : List (Option Nat)) : Nat :=
  bondScore left (selected f).length (commonEdges left right f).length

def bestBondScore (left right : LGraph) : Nat :=
  ((candidates left right).map (candidateBondScore left right)).foldr max 0

theorem selected_length_le (f : List (Option Nat)) : (selected f).length ≤ f.length := by
  simpa [selected] using List.length_filter_le _ (List.range f.length)

theorem bond_best_ge_subgraph (left right : LGraph) (f : List (Option Nat)) (edges : List Edge)
    (hlen : f.length = left.atoms.length)
    (hrange : ∀ x ∈ f, x ∈ choices right)
    (hinj : (f.filterMap id).Nodup)
    (hlabels : labelsAgree left right f = true)
    (hsub : edges.Sublist (commonEdges left right f))
    (hconn : Connected (selected f) edges) :
    bondScore left (selected f).length edges.length ≤ bestBondScore left right := by
  have hf : f ∈ candidates left right := by
    simpa [candidates, mem_assignments, hlen, nodupB_iff, hinj, hlabels,
      (connected_iff _ _).mpr (connected_mono hconn hsub)] using hrange
  have hs := foldMax_ge (List.mem_map.mpr ⟨f, hf, rfl⟩ :
    candidateBondScore left right f ∈ (candidates left right).map (candidateBondScore left right))
  refine Nat.le_trans ?_ hs
  exact Nat.add_le_add_right (Nat.mul_le_mul_right _ hsub.length_le) _

def bondOptimum (left right : LGraph) : Nat × Nat :=
  let base := left.atoms.length + 1
  let best := bestBondScore left right
  (best / base, best % base)

theorem bond_optimum_attained (left right : LGraph) :
    (∃ f ∈ candidates left right,
      bondOptimum left right = ((commonEdges left right f).length, (selected f).length)) ∨
      bondOptimum left right = (0, 0) := by
  have hb := foldMax_mem_or_zero ((candidates left right).map (candidateBondScore left right))
  rcases hb with hm | hz
  · obtain ⟨f, hf, hs⟩ := List.mem_map.mp hm
    refine Or.inl ⟨f, hf, ?_⟩
    have hlen : f.length = left.atoms.length := by
      simp only [candidates, List.mem_filter, mem_assignments] at hf
      exact hf.1.1
    have ha : (selected f).length < left.atoms.length + 1 :=
      Nat.lt_succ_of_le (hlen ▸ selected_length_le f)
    simp only [bondOptimum, bestBondScore, ← hs, candidateBondScore, bondScore]
    rw [Nat.mul_comm, Nat.mul_add_div (Nat.succ_pos _), Nat.div_eq_of_lt ha, Nat.add_zero,
      Nat.mul_add_mod, Nat.mod_eq_of_lt ha]
  · exact Or.inr (by simp [bondOptimum, bestBondScore, hz])

end Graph.Maximum
