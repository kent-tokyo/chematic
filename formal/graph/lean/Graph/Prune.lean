import Graph.Reach

/-!
# MCS branching keeps every optimum

The MCS search grows a connected mapping. At each node it picks a frontier
atom `f` (unmapped, not excluded, joined to the mapping by an allowed bond),
first explores the **include** branch (map `f` along an edge from the
mapping, trying every target atom), and then continues in an **exclude**
state:

* the edges from mapped atoms to `f` are no longer allowed as first steps
  (`dropEdges`);
* for the atom objective, `f` itself is also excluded when every neighbour
  of `f` is mapped (its edge now dropped), excluded, or joined by a bond the
  comparators never allow (`excludeAtom`).

`growth_split` proves the edge step: a valid extension (a `Growth`, in a
`State` whose `adjacent` relation is the extension's own common edges)
either attaches `f` directly to the mapping through an allowed edge, which
the include branch covers, or is still a valid extension once those edges
are dropped. `exclude_atom_safe` proves that the atom step then removes no
extension: no extension of the dropped state contains such an `f`.
`branch_cover` puts both together, so the two branches together cover every
extension of the parent node and the branching never loses an optimum.
Nothing here depends on the objective (atoms or bonds first), the
comparators or the other MCS options: they only change which pairs are
`adjacent`. The size bounds used for pruning are `Graph.Reach`'s.

This was the bug fixed in #1371: excluding `f` unconditionally made the
exhaustive search miss extensions that reach `f` later through another atom.
-/
namespace Graph.Prune
open Graph.Reach

/-- The exclude state for the edges: mapped atoms may no longer take `f` as a
first step. -/
def dropEdges (s : State) (f : Nat) : State :=
  { s with allowed := fun u v => s.allowed u v ∧ ¬ (s.mapped u ∧ v = f) }

/-- The exclude state for the atom. -/
def excludeAtom (s : State) (f : Nat) : State :=
  { s with excluded := fun v => s.excluded v ∨ v = f }

/-- The include branch: the extension attaches `f` to a mapped atom by an
allowed edge. -/
def Included (s : State) (f : Nat) (vertices : List Nat) : Prop :=
  f ∈ vertices ∧ ∃ u, s.mapped u ∧ s.adjacent u f ∧ s.allowed u f

theorem growth_split (s : State) (f : Nat) {vertices : List Nat}
    (growth : Growth s vertices) :
    Included s f vertices ∨ Growth (dropEdges s f) vertices := by
  induction growth with
  | initial => exact Or.inr .initial
  | @extend prior u v growth source hv he edge allowed ih =>
    rcases ih with ⟨hf, w, hw⟩ | ih
    · exact Or.inl ⟨List.mem_cons_of_mem _ hf, w, hw⟩
    · by_cases hcase : s.mapped u ∧ v = f
      · obtain ⟨hm, rfl⟩ := hcase
        exact Or.inl ⟨List.mem_cons_self, u, hm, edge, allowed hm⟩
      · exact Or.inr (.extend ih source hv he edge fun hm => ⟨allowed hm, hcase⟩)

/-- Every atom of an extension other than the first attaches to an earlier
atom or to the mapping. -/
theorem growth_attach (s : State) {vertices : List Nat} (growth : Growth s vertices)
    {v : Nat} (hv : v ∈ vertices) :
    ∃ u, s.adjacent u v ∧ ¬ s.mapped v ∧ ¬ s.excluded v ∧
      ((s.mapped u ∧ s.allowed u v) ∨ (u ∈ vertices ∧ ¬ s.mapped u ∧ ¬ s.excluded u)) := by
  induction growth generalizing v with
  | initial => simp at hv
  | @extend prior u w growth source hw he edge allowed ih =>
    rcases List.mem_cons.mp hv with rfl | hv
    · refine ⟨u, edge, hw, he, ?_⟩
      by_cases hm : s.mapped u
      · exact Or.inl ⟨hm, allowed hm⟩
      · rcases source with h | h
        · exact absurd h hm
        · obtain ⟨_, _, _, hue, _⟩ := ih h
          exact Or.inr ⟨List.mem_cons_of_mem _ h, hm, hue⟩
    · obtain ⟨x, hx, hm, he', hcase⟩ := ih hv
      refine ⟨x, hx, hm, he', ?_⟩
      rcases hcase with h | ⟨h1, h2, h3⟩
      · exact Or.inl h
      · exact Or.inr ⟨List.mem_cons_of_mem _ h1, h2, h3⟩

/-- No extension can attach `f`: mapped neighbours may not take `f` as a
first step, and unmapped neighbours are excluded. -/
def Closed (s : State) (f : Nat) : Prop :=
  ∀ w, s.adjacent w f → (s.mapped w → ¬ s.allowed w f) ∧ (¬ s.mapped w → s.excluded w)

theorem not_mem_of_closed (s : State) (f : Nat) (closed : Closed s f)
    {vertices : List Nat} (growth : Growth s vertices) : f ∉ vertices := by
  intro hf
  obtain ⟨u, edge, _, _, hcase⟩ := growth_attach s growth hf
  rcases hcase with ⟨hm, ha⟩ | ⟨_, hnm, hne⟩
  · exact (closed u edge).1 hm ha
  · exact hne ((closed u edge).2 hnm)

/-- The Rust test (`grow`, atom objective): every neighbour of `f` joined by
an allowed bond is mapped or excluded. After the edges are dropped, that is
`Closed`. -/
theorem closed_dropEdges (s : State) (f : Nat)
    (test : ∀ w, s.adjacent w f → ¬ s.mapped w → s.excluded w) :
    Closed (dropEdges s f) f :=
  fun w edge => ⟨fun hm ha => ha.2 ⟨hm, rfl⟩, test w edge⟩

/-- Excluding an atom that no extension contains keeps every extension. -/
theorem growth_exclude (s : State) (f : Nat) {vertices : List Nat}
    (growth : Growth s vertices) (hf : f ∉ vertices) :
    Growth (excludeAtom s f) vertices := by
  induction growth with
  | initial => exact .initial
  | @extend prior u v growth source hv he edge allowed ih =>
    have hvf : v ≠ f := fun h => hf (h ▸ List.mem_cons_self)
    have hprior : f ∉ prior := fun h => hf (List.mem_cons_of_mem _ h)
    exact .extend (ih hprior) source hv (fun h => h.elim he hvf) edge allowed

/-- The atom step: if the dropped state is `Closed` at `f`, excluding `f`
keeps every extension of the dropped state. -/
theorem exclude_atom_safe (s : State) (f : Nat) (closed : Closed s f)
    {vertices : List Nat} (growth : Growth s vertices) :
    Growth (excludeAtom s f) vertices :=
  growth_exclude s f growth (not_mem_of_closed s f closed growth)

/-- **Branching loses no extension.** Every valid extension of a search node
is covered by the include branch at `f`, or remains valid in the exclude
state: with the edges from the mapping to `f` dropped, and with `f` excluded
too whenever every unmapped neighbour of `f` is excluded (the Rust test). -/
theorem branch_cover (s : State) (f : Nat) {vertices : List Nat}
    (growth : Growth s vertices) :
    Included s f vertices ∨
      (Growth (dropEdges s f) vertices ∧
        ((∀ w, s.adjacent w f → ¬ s.mapped w → s.excluded w) →
          Growth (excludeAtom (dropEdges s f) f) vertices)) := by
  rcases growth_split s f growth with h | h
  · exact Or.inl h
  · exact Or.inr ⟨h, fun test => exclude_atom_safe _ f (closed_dropEdges s f test) h⟩

end Graph.Prune
