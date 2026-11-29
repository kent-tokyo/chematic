/-!
# Common-substructure certificates: query embeddings

An MCS result is a query graph `Q` (allowed atomic numbers per atom, allowed
bond classes per bond). It is a common substructure of inputs `A` and `B` iff
it embeds into both. `IsEmbedding Q G f` is that statement for one input:
`f` maps query atoms injectively to atoms of `G`, every atom label is allowed,
and every query bond lands on a bond of `G` with an allowed class
(non-induced, as in RDKit FMCS).

Proved here:

* `checkEmbedding_iff`: the executable checker decides exactly `IsEmbedding`;
* `embedding_atoms_le`, `embedding_bonds_le`: an embedded query is no larger
  than the graph (so MCS(A, B) is bounded by both inputs);
* `embedding_onto_atoms`, `embedding_onto_bonds`: an embedding that has as
  many atoms and bonds as a simple graph `G` is onto, i.e. an isomorphism of
  the underlying graphs. This is what turns the counts reported for
  MCS(G, G) into "the MCS **is** G".
-/

namespace Graph

/-- Atom labels and bonds `(u, v, class)`. -/
structure LGraph where
  atoms : List Nat
  bonds : List (Nat × Nat × Nat)
  deriving Repr

/-- Allowed labels per query atom and allowed classes per query bond. -/
structure Query where
  atoms : List (List Nat)
  bonds : List (Nat × Nat × List Nat)
  deriving Repr

/-- Edge `e` joins `x` and `y` (either direction). -/
def joins (x y : Nat) (e : Nat × Nat × Nat) : Bool :=
  (e.1 == x && e.2.1 == y) || (e.1 == y && e.2.1 == x)

structure IsEmbedding (Q : Query) (G : LGraph) (f : List Nat) : Prop where
  len : f.length = Q.atoms.length
  inj : f.Nodup
  atoms : ∀ i, i < f.length → ∃ x z, f[i]? = some x ∧ G.atoms[x]? = some z ∧
    z ∈ Q.atoms[i]?.getD []
  bonds : ∀ q ∈ Q.bonds, ∃ x y, f[q.1]? = some x ∧ f[q.2.1]? = some y ∧
    ∃ e ∈ G.bonds, joins x y e = true ∧ e.2.2 ∈ q.2.2

def nodupB : List Nat → Bool
  | [] => true
  | x :: xs => !xs.contains x && nodupB xs

theorem nodupB_iff (l : List Nat) : nodupB l = true ↔ l.Nodup := by
  induction l with
  | nil => simp [nodupB]
  | cons x xs ih => simp [nodupB, ih, List.nodup_cons]

def atomOk (Q : Query) (G : LGraph) (f : List Nat) (i : Nat) : Bool :=
  match f[i]? with
  | some x => match G.atoms[x]? with
    | some z => (Q.atoms[i]?.getD []).contains z
    | none => false
  | none => false

def bondOk (G : LGraph) (f : List Nat) (q : Nat × Nat × List Nat) : Bool :=
  match f[q.1]?, f[q.2.1]? with
  | some x, some y => G.bonds.any fun e => joins x y e && q.2.2.contains e.2.2
  | _, _ => false

def checkEmbedding (Q : Query) (G : LGraph) (f : List Nat) : Bool :=
  f.length == Q.atoms.length && nodupB f &&
  (List.range f.length).all (atomOk Q G f) && Q.bonds.all (bondOk G f)

theorem atomOk_iff (Q : Query) (G : LGraph) (f : List Nat) (i : Nat) :
    atomOk Q G f i = true ↔ ∃ x z, f[i]? = some x ∧ G.atoms[x]? = some z ∧
      z ∈ Q.atoms[i]?.getD [] := by
  unfold atomOk
  cases hf : f[i]? with
  | none => simp
  | some x =>
    cases hg : G.atoms[x]? with
    | none => simp [hg]
    | some z => simp [hg]

theorem bondOk_iff (G : LGraph) (f : List Nat) (q : Nat × Nat × List Nat) :
    bondOk G f q = true ↔ ∃ x y, f[q.1]? = some x ∧ f[q.2.1]? = some y ∧
      ∃ e ∈ G.bonds, joins x y e = true ∧ e.2.2 ∈ q.2.2 := by
  unfold bondOk
  cases h1 : f[q.1]? <;> cases h2 : f[q.2.1]? <;> simp

/-- The executable checker decides exactly the specification. -/
theorem checkEmbedding_iff (Q : Query) (G : LGraph) (f : List Nat) :
    checkEmbedding Q G f = true ↔ IsEmbedding Q G f := by
  simp only [checkEmbedding, Bool.and_eq_true, beq_iff_eq, nodupB_iff, List.all_eq_true,
    List.mem_range, atomOk_iff, bondOk_iff]
  constructor
  · intro ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩; exact ⟨h1, h2, h3, h4⟩
  · intro ⟨h1, h2, h3, h4⟩; exact ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩

/-! ## Pigeonhole on duplicate-free lists -/

theorem nodup_length_le {α} [DecidableEq α] {l m : List α} (hl : l.Nodup)
    (hs : ∀ x ∈ l, x ∈ m) : l.length ≤ m.length := by
  induction l generalizing m with
  | nil => simp
  | cons a t ih =>
    rw [List.nodup_cons] at hl
    have ha : a ∈ m := hs a (by simp)
    have ht : ∀ x ∈ t, x ∈ m.erase a := fun x hx =>
      (List.mem_erase_of_ne (fun h => hl.1 (by rw [← h]; exact hx))).mpr (hs x (by simp [hx]))
    have := ih hl.2 ht
    rw [List.length_erase_of_mem ha] at this
    have : 0 < m.length := List.length_pos_of_mem ha
    simp; omega

theorem nodup_onto {α} [DecidableEq α] {l m : List α} (hl : l.Nodup)
    (hs : ∀ x ∈ l, x ∈ m) (hlen : l.length = m.length) : ∀ x ∈ m, x ∈ l := by
  intro x hx
  apply Classical.byContradiction
  intro hn
  have hs' : ∀ y ∈ l, y ∈ m.erase x := fun y hy =>
    (List.mem_erase_of_ne (fun h => hn (by rw [← h]; exact hy))).mpr (hs y hy)
  have := nodup_length_le hl hs'
  rw [List.length_erase_of_mem hx] at this
  have : 0 < m.length := List.length_pos_of_mem hx
  omega

/-- A duplicate-free list is injective as an index map. -/
theorem nodup_getElem?_inj {α} {l : List α} (hl : l.Nodup) {i j : Nat} {x : α}
    (hi : l[i]? = some x) (hj : l[j]? = some x) : i = j := by
  induction l generalizing i j with
  | nil => simp at hi
  | cons a t ih =>
    rw [List.nodup_cons] at hl
    cases i <;> cases j
    · rfl
    · rename_i j
      simp only [List.getElem?_cons_zero, Option.some.injEq, List.getElem?_cons_succ] at hi hj
      subst hi
      exact absurd (List.mem_of_getElem? hj) hl.1
    · rename_i i
      simp only [List.getElem?_cons_zero, Option.some.injEq, List.getElem?_cons_succ] at hi hj
      subst hj
      exact absurd (List.mem_of_getElem? hi) hl.1
    · simp only [List.getElem?_cons_succ] at hi hj
      simp [ih hl.2 hi hj]

/-- `map` keeps a list duplicate-free if the function is injective on it. -/
theorem nodup_map_on {α β} {f : α → β} {l : List α} (hl : l.Nodup)
    (hf : ∀ x ∈ l, ∀ y ∈ l, f x = f y → x = y) : (l.map f).Nodup := by
  induction l with
  | nil => simp
  | cons a t ih =>
    rw [List.nodup_cons] at hl
    rw [List.map_cons, List.nodup_cons]
    refine ⟨?_, ih hl.2 (fun x hx y hy => hf x (by simp [hx]) y (by simp [hy]))⟩
    intro hm
    obtain ⟨b, hb, hfb⟩ := List.mem_map.mp hm
    have := hf b (by simp [hb]) a (by simp) hfb
    exact hl.1 (this ▸ hb)

/-! ## Size bounds and ontoness -/

theorem embedding_elem_lt {Q : Query} {G : LGraph} {f : List Nat}
    (h : IsEmbedding Q G f) : ∀ x ∈ f, x ∈ List.range G.atoms.length := by
  intro x hx
  obtain ⟨i, hi, rfl⟩ := List.getElem_of_mem hx
  obtain ⟨x', z, hx', hz, -⟩ := h.atoms i hi
  rw [List.getElem?_eq_getElem hi, Option.some.injEq] at hx'
  subst hx'
  simp only [List.mem_range]
  exact (List.getElem?_eq_some_iff.mp hz).1

/-- An embedded query has at most as many atoms as the graph. -/
theorem embedding_atoms_le {Q : Query} {G : LGraph} {f : List Nat}
    (h : IsEmbedding Q G f) : Q.atoms.length ≤ G.atoms.length := by
  have := nodup_length_le h.inj (embedding_elem_lt h)
  have := h.len
  simp at *; omega

/-- With as many atoms as the graph, the embedding hits every atom. -/
theorem embedding_onto_atoms {Q : Query} {G : LGraph} {f : List Nat}
    (h : IsEmbedding Q G f) (hn : Q.atoms.length = G.atoms.length) :
    ∀ x, x < G.atoms.length → x ∈ f := by
  intro x hx
  exact nodup_onto h.inj (embedding_elem_lt h) (by simp [h.len, hn]) x (by simpa using hx)

/-- Unordered key of an edge. -/
def key (x y : Nat) : Nat × Nat := (min x y, max x y)

/-- A simple graph: no self-loops, no parallel edges. -/
def Simple (G : LGraph) : Prop :=
  (∀ e ∈ G.bonds, e.1 ≠ e.2.1) ∧ (G.bonds.map fun e => key e.1 e.2.1).Nodup

def QSimple (Q : Query) : Prop :=
  (∀ q ∈ Q.bonds, q.1 ≠ q.2.1) ∧ (Q.bonds.map fun q => key q.1 q.2.1).Nodup

theorem key_eq_iff {a b c d : Nat} :
    key a b = key c d ↔ (a = c ∧ b = d) ∨ (a = d ∧ b = c) := by
  simp only [key, Prod.mk.injEq]
  omega

/-- The bond keys a query's bonds land on under `f`. -/
def imageKeys (Q : Query) (f : List Nat) : List (Nat × Nat) :=
  Q.bonds.map fun q => key (f[q.1]?.getD 0) (f[q.2.1]?.getD 0)

theorem imageKeys_sub {Q : Query} {G : LGraph} {f : List Nat} (h : IsEmbedding Q G f) :
    ∀ k ∈ imageKeys Q f, k ∈ G.bonds.map fun e => key e.1 e.2.1 := by
  intro k hk
  obtain ⟨q, hq, rfl⟩ := List.mem_map.mp hk
  obtain ⟨x, y, hx, hy, e, he, hj, -⟩ := h.bonds q hq
  refine List.mem_map.mpr ⟨e, he, ?_⟩
  rw [hx, hy]
  simp only [Option.getD_some, joins, Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at hj ⊢
  rw [key_eq_iff]
  omega

theorem imageKeys_nodup {Q : Query} {G : LGraph} {f : List Nat} (h : IsEmbedding Q G f)
    (hq : QSimple Q) : (imageKeys Q f).Nodup := by
  -- First collapse each query bond to its key, then map keys through `f`.
  have hcomp : imageKeys Q f = (Q.bonds.map fun q => key q.1 q.2.1).map
      (fun k => key (f[k.1]?.getD 0) (f[k.2]?.getD 0)) := by
    simp only [imageKeys, List.map_map]
    apply List.map_congr_left
    intro q _
    simp only [Function.comp, key]
    by_cases hle : q.1 ≤ q.2.1
    · simp [Nat.min_eq_left hle, Nat.max_eq_right hle]
    · have : q.2.1 ≤ q.1 := by omega
      simp only [Nat.min_eq_right this, Nat.max_eq_left this, Prod.mk.injEq]
      omega
  rw [hcomp]
  apply nodup_map_on hq.2
  intro k1 hk1 k2 hk2 heq
  obtain ⟨q1, hq1, rfl⟩ := List.mem_map.mp hk1
  obtain ⟨q2, hq2, rfl⟩ := List.mem_map.mp hk2
  obtain ⟨x1, y1, hx1, hy1, -⟩ := h.bonds q1 hq1
  obtain ⟨x2, y2, hx2, hy2, -⟩ := h.bonds q2 hq2
  -- f at min/max of a query key is f at its two ends, in some order.
  have ends : ∀ (a b x y : Nat), f[a]? = some x → f[b]? = some y →
      f[(key a b).1]?.getD 0 = (if a ≤ b then x else y) ∧
      f[(key a b).2]?.getD 0 = (if a ≤ b then y else x) := by
    intro a b x y ha hb
    simp only [key]
    by_cases hab : a ≤ b
    · simp [Nat.min_eq_left hab, Nat.max_eq_right hab, ha, hb, hab]
    · have : b ≤ a := by omega
      simp [Nat.min_eq_right this, Nat.max_eq_left this, ha, hb, hab]
  obtain ⟨e1a, e1b⟩ := ends _ _ _ _ hx1 hy1
  obtain ⟨e2a, e2b⟩ := ends _ _ _ _ hx2 hy2
  rw [e1a, e1b, e2a, e2b, key_eq_iff] at heq
  have inj := fun {i j x} (hi : f[i]? = some x) (hj : f[j]? = some x) =>
    nodup_getElem?_inj h.inj hi hj
  rw [key_eq_iff]
  by_cases h1 : q1.1 ≤ q1.2.1 <;> by_cases h2 : q2.1 ≤ q2.2.1 <;>
    simp only [h1, h2, if_true, if_false] at heq
  all_goals
    rcases heq with ⟨ha, hb⟩ | ⟨ha, hb⟩ <;> subst ha <;> subst hb
  all_goals
    first
    | (have := inj hx1 hx2; have := inj hy1 hy2; omega)
    | (have := inj hx1 hy2; have := inj hy1 hx2; omega)
    | (have := inj hx1 hx2; have := inj hy1 hy2; omega)

/-- An embedded simple query has at most as many bonds as the graph. -/
theorem embedding_bonds_le {Q : Query} {G : LGraph} {f : List Nat}
    (h : IsEmbedding Q G f) (hq : QSimple Q) : Q.bonds.length ≤ G.bonds.length := by
  have := nodup_length_le (imageKeys_nodup h hq) (imageKeys_sub h)
  simpa [imageKeys] using this

/-- With as many bonds as the simple graph `G`, every bond of `G` is the
image of a query bond. -/
theorem embedding_onto_bonds {Q : Query} {G : LGraph} {f : List Nat}
    (h : IsEmbedding Q G f) (hq : QSimple Q) (hn : Q.bonds.length = G.bonds.length) :
    ∀ e ∈ G.bonds, key e.1 e.2.1 ∈ imageKeys Q f := by
  intro e he
  exact nodup_onto (imageKeys_nodup h hq) (imageKeys_sub h) (by simp [imageKeys, hn])
    _ (List.mem_map.mpr ⟨e, he, rfl⟩)

/-- Summary: an embedding of a simple query into `G` with |atoms| and |bonds|
equal to `G`'s is a bijection on atoms and on bonds, i.e. `Q ≅ G` as graphs. -/
theorem embedding_iso {Q : Query} {G : LGraph} {f : List Nat}
    (h : IsEmbedding Q G f) (hq : QSimple Q)
    (ha : Q.atoms.length = G.atoms.length) (hb : Q.bonds.length = G.bonds.length) :
    (∀ x, x < G.atoms.length → x ∈ f) ∧ (∀ e ∈ G.bonds, key e.1 e.2.1 ∈ imageKeys Q f) :=
  ⟨embedding_onto_atoms h ha, embedding_onto_bonds h hq hb⟩

end Graph
