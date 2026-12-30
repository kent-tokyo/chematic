/-!
# Orbit pruning in a search for the smallest leaf

`canonical_search.rs` walks the individualization tree and, in a target cell,
descends only into one atom per automorphism orbit. The model is a tree:
`kids s` are a state's children (none at a leaf) and `val s` is the string
written at a leaf.

A map `g` on states is a `Symmetry` when it carries children to children and
keeps values. For the search, `g` is a graph automorphism, and the two
conditions say that refinement and the SMILES writer do not depend on atom
indices; that part is assumed here and tested in Rust.

* `leaves_symm`: a state and its image have the same leaf values.
* `Symmetry.comp`: symmetries compose, so an orbit built by joining verified
  pairs is still covered by one representative.
* `pruned_leaves`: keeping, in every node, representatives that reach every
  child by a symmetry loses no leaf value and adds none.
* `pruned_min`: so both trees have the same smallest value.
-/
namespace Graph.Orbit

variable {S V : Type}

/-- The values at the leaves, down to depth `n`. -/
def leaves (kids : S → List S) (val : S → V) : Nat → S → List V
  | 0, s => [val s]
  | n + 1, s =>
    if (kids s).isEmpty then [val s] else (kids s).flatMap (leaves kids val n)

structure Symmetry (kids : S → List S) (val : S → V) (g : S → S) : Prop where
  kids_iff : ∀ s c, c ∈ kids (g s) ↔ ∃ c', c' ∈ kids s ∧ c = g c'
  val_eq : ∀ s, val (g s) = val s

theorem Symmetry.comp {kids : S → List S} {val : S → V} {g h : S → S}
    (hg : Symmetry kids val g) (hh : Symmetry kids val h) :
    Symmetry kids val (fun s => g (h s)) := by
  refine ⟨fun s c => ?_, fun s => ?_⟩
  · rw [hg.kids_iff]
    constructor
    · rintro ⟨d, hd, rfl⟩
      obtain ⟨e, he, rfl⟩ := (hh.kids_iff s d).1 hd
      exact ⟨e, he, rfl⟩
    · rintro ⟨e, he, rfl⟩
      exact ⟨h e, (hh.kids_iff s _).2 ⟨e, he, rfl⟩, rfl⟩
  · rw [hg.val_eq, hh.val_eq]

theorem empty_symm {kids : S → List S} {val : S → V} {g : S → S}
    (hg : Symmetry kids val g) (s : S) : (kids (g s)).isEmpty = (kids s).isEmpty := by
  rw [Bool.eq_iff_iff, List.isEmpty_iff, List.isEmpty_iff]
  constructor
  · intro h
    apply List.eq_nil_iff_forall_not_mem.2
    intro c hc
    have : g c ∈ kids (g s) := (hg.kids_iff s _).2 ⟨c, hc, rfl⟩
    rw [h] at this; simp at this
  · intro h
    apply List.eq_nil_iff_forall_not_mem.2
    intro c hc
    obtain ⟨c', hc', _⟩ := (hg.kids_iff s c).1 hc
    rw [h] at hc'; simp at hc'

theorem leaves_symm {kids : S → List S} {val : S → V} {g : S → S}
    (hg : Symmetry kids val g) (n : Nat) (s : S) (v : V) :
    v ∈ leaves kids val n (g s) ↔ v ∈ leaves kids val n s := by
  induction n generalizing s with
  | zero => simp [leaves, hg.val_eq]
  | succ n ih =>
    simp only [leaves, empty_symm hg]
    split
    · simp [hg.val_eq]
    · simp only [List.mem_flatMap]
      constructor
      · rintro ⟨c, hc, hv⟩
        obtain ⟨c', hc', rfl⟩ := (hg.kids_iff s c).1 hc
        exact ⟨c', hc', (ih c').1 hv⟩
      · rintro ⟨c, hc, hv⟩
        exact ⟨g c, (hg.kids_iff s _).2 ⟨c, hc, rfl⟩, (ih c).2 hv⟩

/-- `reps s` are children of `s` that reach every child by a symmetry. -/
structure Cover (kids : S → List S) (val : S → V) (reps : S → List S) : Prop where
  sub : ∀ s r, r ∈ reps s → r ∈ kids s
  cover : ∀ s c, c ∈ kids s → ∃ r g, r ∈ reps s ∧ Symmetry kids val g ∧ c = g r

theorem empty_cover {kids : S → List S} {val : S → V} {reps : S → List S}
    (h : Cover kids val reps) (s : S) : (reps s).isEmpty = (kids s).isEmpty := by
  rw [Bool.eq_iff_iff, List.isEmpty_iff, List.isEmpty_iff]
  constructor
  · intro hr
    apply List.eq_nil_iff_forall_not_mem.2
    intro c hc
    obtain ⟨r, _, hmem, _⟩ := h.cover s c hc
    rw [hr] at hmem; simp at hmem
  · intro hk
    apply List.eq_nil_iff_forall_not_mem.2
    intro r hr
    have := h.sub s r hr
    rw [hk] at this; simp at this

/-- Pruning to representatives keeps exactly the same leaf values. -/
theorem pruned_leaves {kids : S → List S} {val : S → V} {reps : S → List S}
    (h : Cover kids val reps) (n : Nat) (s : S) (v : V) :
    v ∈ leaves reps val n s ↔ v ∈ leaves kids val n s := by
  induction n generalizing s with
  | zero => simp [leaves]
  | succ n ih =>
    simp only [leaves, empty_cover h]
    split
    · exact Iff.rfl
    · simp only [List.mem_flatMap]
      constructor
      · rintro ⟨r, hr, hv⟩
        exact ⟨r, h.sub s r hr, (ih r).1 hv⟩
      · rintro ⟨c, hc, hv⟩
        obtain ⟨r, g, hr, hg, rfl⟩ := h.cover s c hc
        exact ⟨r, hr, (ih r).2 ((leaves_symm hg n r v).1 hv)⟩

/-- `m` is the smallest of `l` for the order `le`. -/
def IsMin (le : V → V → Prop) (l : List V) (m : V) : Prop := m ∈ l ∧ ∀ v ∈ l, le m v

/-- The smallest value of the pruned tree is that of the full tree. -/
theorem pruned_min {kids : S → List S} {val : S → V} {reps : S → List S}
    (h : Cover kids val reps) (le : V → V → Prop) (n : Nat) (s : S) (m : V) :
    IsMin le (leaves reps val n s) m ↔ IsMin le (leaves kids val n s) m := by
  simp only [IsMin, pruned_leaves h]

end Graph.Orbit
