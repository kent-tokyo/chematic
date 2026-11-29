import Graph.Remap
/-!
# Graph edits: a reference model of `Molecule::remove_atom`, `remove_bond` and
# `renumber_atoms`

`Mol` is the part of `chematic_core::Molecule` that edits must carry along:
atoms and bonds (with opaque payloads: element, charge, tag, R label, bond
order, ...), per-atom neighbour slots, and every side table keyed by an atom
or bond index (stashed bond directions and their anchor atoms, explicit
"unspecified" double-bond marks, stereo neighbour frames, enhanced stereo
groups).

`removeAtom`, `removeBond` and `renumber` are the intended semantics written as
simply as possible. The theorems below are what makes them the specification:

* atoms and bonds keep their payloads under the index maps (`*_atom`,
  `*_bond` theorems);
* every side-table entry of the result comes from an entry of the input, and
  is attached to the **same physical bond / atom** (`*_dir_follows_bond`,
  `*_frame_follows_atom`, ...): an edit can drop metadata of a deleted object
  but never moves it onto another one;
* `renumber` by the identity order is the identity on well-formed molecules
  (`renumber_id`): no attribute, S-group-like table or frame is lost.

The differential test (`Main.lean`) then checks that the Rust result is
**equal** to the reference result, field by field.
-/

namespace Graph

/-- Stereo neighbour frames use these two values for "implicit H" and "vacant". -/
def hSentinel : Nat := 4294967295
def vacantSentinel : Nat := 4294967294
def isSentinel (x : Nat) : Bool := x == hSentinel || x == vacantSentinel

structure Bond where
  u : Nat
  v : Nat
  payload : String
  deriving DecidableEq, Repr, Inhabited

structure Group where
  kind : String
  atoms : List Nat
  bonds : List Nat
  deriving DecidableEq, Repr

structure Mol where
  atoms : List String
  bonds : List Bond
  /-- `adj[i]` = neighbour slots of atom `i`: `(neighbour, bond index)`. -/
  adj : List (List (Nat × Nat))
  dirs : List (Nat × String)
  anchors : List (Nat × Nat)
  unspec : List Nat
  frames : List (Nat × List Nat)
  groups : List Group
  deriving DecidableEq, Repr

/-- Neighbour slots rebuilt in bond order (Rust `rebuild_adjacency`). -/
def rebuildAdj (n : Nat) (bonds : List Bond) : List (List (Nat × Nat)) :=
  (List.range n).map fun i =>
    bonds.zipIdx.filterMap fun (b, j) =>
      if b.u = i then some (b.v, j) else if b.v = i then some (b.u, j) else none

/-! ## Atom removal -/

def touches (k : Nat) (b : Bond) : Bool := b.u == k || b.v == k

def relabel (r : Nat → Option Nat) (b : Bond) : Bond :=
  { b with u := (r b.u).getD 0, v := (r b.v).getD 0 }

/-- Old → new bond index when atom `k` is removed. -/
def atomBondRemap (k : Nat) (M : Mol) : Nat → Option Nat :=
  keepRemap (fun b => !touches k b) M.bonds

def removeAtom (k : Nat) (M : Mol) : Mol :=
  let ra := dropRemap k
  let rb := atomBondRemap k M
  let bonds := (M.bonds.filter (fun b => !touches k b)).map (relabel ra)
  { atoms := M.atoms.eraseIdx k
    bonds := bonds
    adj := rebuildAdj (M.atoms.length - 1) bonds
    dirs := M.dirs.filterMap fun (b, d) => (rb b).map (·, d)
    anchors := M.anchors.filterMap fun (b, a) =>
      match rb b, ra a with
      | some b', some a' => some (b', a')
      | _, _ => none
    unspec := M.unspec.filterMap rb
    frames := M.frames.filterMap fun (c, fr) =>
      (ra c).map fun c' => (c', fr.filterMap fun x => if isSentinel x then some x else ra x)
    groups := M.groups.filterMap fun g =>
      let atoms := g.atoms.filterMap ra
      let bonds := g.bonds.filterMap rb
      if atoms.isEmpty && bonds.isEmpty then none else some { g with atoms, bonds } }

/-- Atoms keep their payload: new slot `j` holds what old slot `i` held. -/
theorem removeAtom_atom (k : Nat) (M : Mol) {i j : Nat} (h : dropRemap k i = some j) :
    (removeAtom k M).atoms[j]? = M.atoms[i]? :=
  getElem?_eraseIdx_dropRemap M.atoms h

/-- A surviving bond keeps its payload and its two (renumbered) atoms. -/
theorem removeAtom_bond (k : Nat) (M : Mol) {b b' : Nat}
    (h : atomBondRemap k M b = some b') :
    ∃ x, M.bonds[b]? = some x ∧ touches k x = false ∧
      (removeAtom k M).bonds[b']? = some (relabel (dropRemap k) x) ∧
      dropRemap k x.u = some (relabel (dropRemap k) x).u ∧
      dropRemap k x.v = some (relabel (dropRemap k) x).v := by
  obtain ⟨x, hx, hp⟩ := keepRemap_some _ _ h
  have hf := getElem?_filter_keepRemap _ _ h
  refine ⟨x, hx, by simpa using hp, ?_, ?_, ?_⟩
  · simp only [removeAtom, List.getElem?_map, hf, hx, Option.map_some]
  · have : x.u ≠ k := by simp [touches] at hp; exact hp.1
    simp only [relabel]
    cases hr : dropRemap k x.u with
    | none => exact absurd ((dropRemap_none_iff k x.u).mp hr) this
    | some a => rfl
  · have : x.v ≠ k := by simp [touches] at hp; exact hp.2
    simp only [relabel]
    cases hr : dropRemap k x.v with
    | none => exact absurd ((dropRemap_none_iff k x.v).mp hr) this
    | some a => rfl

/-- Bond indices of survivors stay distinct. -/
theorem atomBondRemap_inj (k : Nat) (M : Mol) {b c b' : Nat}
    (h : atomBondRemap k M b = some b') (h' : atomBondRemap k M c = some b') : b = c :=
  keepRemap_inj _ _ h h'

/-- A stashed bond direction of the result was stashed, with the same value,
on the same physical bond of the input. -/
theorem removeAtom_dir_follows_bond (k : Nat) (M : Mol) {b' : Nat} {d : String}
    (h : (b', d) ∈ (removeAtom k M).dirs) :
    ∃ b x, (b, d) ∈ M.dirs ∧ M.bonds[b]? = some x ∧
      (removeAtom k M).bonds[b']? = some (relabel (dropRemap k) x) := by
  simp only [removeAtom, List.mem_filterMap] at h
  obtain ⟨⟨b, d0⟩, hm, he⟩ := h
  cases hb : atomBondRemap k M b with
  | none => simp [hb] at he
  | some c =>
    simp only [hb, Option.map_some, Option.some.injEq, Prod.mk.injEq] at he
    obtain ⟨rfl, rfl⟩ := he
    obtain ⟨x, hx, -, hnew, -⟩ := removeAtom_bond k M hb
    exact ⟨b, x, hm, hx, hnew⟩

/-- Conversely no direction of a surviving bond is lost. -/
theorem removeAtom_dir_kept (k : Nat) (M : Mol) {b b' : Nat} {d : String}
    (hm : (b, d) ∈ M.dirs) (h : atomBondRemap k M b = some b') :
    (b', d) ∈ (removeAtom k M).dirs := by
  simp only [removeAtom, List.mem_filterMap]
  exact ⟨(b, d), hm, by simp [h]⟩

/-- Same for the explicit "unspecified double bond" marks. -/
theorem removeAtom_unspec_follows_bond (k : Nat) (M : Mol) {b' : Nat}
    (h : b' ∈ (removeAtom k M).unspec) :
    ∃ b x, b ∈ M.unspec ∧ M.bonds[b]? = some x ∧
      (removeAtom k M).bonds[b']? = some (relabel (dropRemap k) x) := by
  simp only [removeAtom, List.mem_filterMap] at h
  obtain ⟨b, hm, hb⟩ := h
  obtain ⟨x, hx, -, hnew, -⟩ := removeAtom_bond k M hb
  exact ⟨b, x, hm, hx, hnew⟩

/-- A stereo frame of the result belongs to the same atom as in the input,
and lists the same neighbours (renumbered), minus the removed atom. -/
theorem removeAtom_frame_follows_atom (k : Nat) (M : Mol) {c' : Nat} {fr' : List Nat}
    (h : (c', fr') ∈ (removeAtom k M).frames) :
    ∃ c fr, (c, fr) ∈ M.frames ∧ dropRemap k c = some c' ∧
      (removeAtom k M).atoms[c']? = M.atoms[c]? ∧
      fr' = fr.filterMap fun x => if isSentinel x then some x else dropRemap k x := by
  simp only [removeAtom, List.mem_filterMap] at h
  obtain ⟨⟨c, fr⟩, hm, he⟩ := h
  cases hc : dropRemap k c with
  | none => simp [hc] at he
  | some c0 =>
    simp only [hc, Option.map_some, Option.some.injEq, Prod.mk.injEq] at he
    obtain ⟨rfl, rfl⟩ := he
    exact ⟨c, fr, hm, hc, removeAtom_atom k M hc, rfl⟩

/-! ## Bond removal -/

def removeBond (b : Nat) (M : Mol) : Mol :=
  let rb := dropRemap b
  let bonds := M.bonds.eraseIdx b
  { M with
    bonds := bonds
    adj := rebuildAdj M.atoms.length bonds
    dirs := M.dirs.filterMap fun (c, d) => (rb c).map (·, d)
    anchors := M.anchors.filterMap fun (c, a) => (rb c).map (·, a)
    unspec := M.unspec.filterMap rb
    groups := M.groups.filterMap fun g =>
      let bonds := g.bonds.filterMap rb
      if g.atoms.isEmpty && bonds.isEmpty then none else some { g with bonds } }

theorem removeBond_bond (b : Nat) (M : Mol) {c c' : Nat} (h : dropRemap b c = some c') :
    (removeBond b M).bonds[c']? = M.bonds[c]? :=
  getElem?_eraseIdx_dropRemap M.bonds h

theorem removeBond_atoms (b : Nat) (M : Mol) : (removeBond b M).atoms = M.atoms := rfl
theorem removeBond_frames (b : Nat) (M : Mol) : (removeBond b M).frames = M.frames := rfl

theorem removeBond_dir_follows_bond (b : Nat) (M : Mol) {c' : Nat} {d : String}
    (h : (c', d) ∈ (removeBond b M).dirs) :
    ∃ c, (c, d) ∈ M.dirs ∧ (removeBond b M).bonds[c']? = M.bonds[c]? := by
  simp only [removeBond, List.mem_filterMap] at h
  obtain ⟨⟨c, d0⟩, hm, he⟩ := h
  cases hc : dropRemap b c with
  | none => simp [hc] at he
  | some c0 =>
    simp only [hc, Option.map_some, Option.some.injEq, Prod.mk.injEq] at he
    obtain ⟨rfl, rfl⟩ := he
    exact ⟨c, hm, removeBond_bond b M hc⟩

theorem removeBond_anchor_follows_bond (b : Nat) (M : Mol) {c' a : Nat}
    (h : (c', a) ∈ (removeBond b M).anchors) :
    ∃ c, (c, a) ∈ M.anchors ∧ (removeBond b M).bonds[c']? = M.bonds[c]? := by
  simp only [removeBond, List.mem_filterMap] at h
  obtain ⟨⟨c, a0⟩, hm, he⟩ := h
  cases hc : dropRemap b c with
  | none => simp [hc] at he
  | some c0 =>
    simp only [hc, Option.map_some, Option.some.injEq, Prod.mk.injEq] at he
    obtain ⟨rfl, rfl⟩ := he
    exact ⟨c, hm, removeBond_bond b M hc⟩

/-! ## Renumbering

`perm[new] = old` (Rust `renumber_atoms(new_order)`), `inv[old] = new`. Bond
indices and each atom's neighbour-slot order are unchanged. -/

def renumber (perm inv : List Nat) (M : Mol) : Mol :=
  let r := fun x => inv[x]?.getD x
  { atoms := perm.map fun o => M.atoms[o]?.getD ""
    bonds := M.bonds.map fun b => { b with u := r b.u, v := r b.v }
    adj := perm.map fun o => (M.adj[o]?.getD []).map fun (nb, bd) => (r nb, bd)
    dirs := M.dirs
    anchors := M.anchors.map fun (b, a) => (b, r a)
    unspec := M.unspec
    frames := M.frames.map fun (c, fr) => (r c, fr.map fun x => if isSentinel x then x else r x)
    groups := M.groups.map fun g => { g with atoms := g.atoms.map r } }

/-- `perm` and `inv` are inverse permutations of `[0, n)`. -/
structure IsPerm (n : Nat) (perm inv : List Nat) : Prop where
  len : perm.length = n
  len_inv : inv.length = n
  left : ∀ i, i < n → ∃ j, inv[i]? = some j ∧ perm[j]? = some i

/-- Atom `i` of the input is atom `inv[i]` of the result, with the same payload. -/
theorem renumber_atom {n : Nat} {perm inv : List Nat} (hp : IsPerm n perm inv)
    (M : Mol) {i : Nat} (hi : i < n) (hM : M.atoms.length = n) :
    ∃ j, inv[i]? = some j ∧ (renumber perm inv M).atoms[j]? = M.atoms[i]? := by
  obtain ⟨j, hj, hpj⟩ := hp.left i hi
  refine ⟨j, hj, ?_⟩
  simp only [renumber, List.getElem?_map, hpj, Option.map_some]
  have : i < M.atoms.length := by omega
  simp [List.getElem?_eq_getElem this]

/-- Bond `c` joins the images of the atoms it joined; payload unchanged. -/
theorem renumber_bond (perm inv : List Nat) (M : Mol) (c : Nat) :
    (renumber perm inv M).bonds[c]? =
      M.bonds[c]?.map fun b => { b with u := inv[b.u]?.getD b.u, v := inv[b.v]?.getD b.v } := by
  simp [renumber]

/-- Bond-keyed tables are untouched, because bond indices are. -/
theorem renumber_dirs (perm inv : List Nat) (M : Mol) :
    (renumber perm inv M).dirs = M.dirs ∧ (renumber perm inv M).unspec = M.unspec :=
  ⟨rfl, rfl⟩

/-- Every atom and bond index in `M` is in range (and frames hold atoms or
sentinels). -/
structure WellFormed (M : Mol) : Prop where
  adj_len : M.adj.length = M.atoms.length
  bonds : ∀ b ∈ M.bonds, b.u < M.atoms.length ∧ b.v < M.atoms.length
  adj : ∀ l ∈ M.adj, ∀ p ∈ l, p.1 < M.atoms.length
  anchors : ∀ p ∈ M.anchors, p.2 < M.atoms.length
  frames : ∀ p ∈ M.frames, p.1 < M.atoms.length ∧
    ∀ x ∈ p.2, isSentinel x = false → x < M.atoms.length
  groups : ∀ g ∈ M.groups, ∀ a ∈ g.atoms, a < M.atoms.length

theorem range_getD {n x : Nat} (h : x < n) : (List.range n)[x]?.getD x = x := by
  simp [List.getElem?_range h]

theorem map_range_getElem? {α} (l : List α) (d : α) :
    (List.range l.length).map (fun o => l[o]?.getD d) = l := by
  apply List.ext_getElem
  · simp
  · intro i h1 h2
    simp [List.getElem?_eq_getElem h2]

/-- The identity renumbering changes nothing: in particular it keeps every
side table (contrast: RDKit drops molecule-level properties and S-groups on
any atom reordering, even the identity). -/
theorem renumber_id (M : Mol) (hw : WellFormed M) :
    renumber (List.range M.atoms.length) (List.range M.atoms.length) M = M := by
  obtain ⟨atoms, bonds, adj, dirs, anchors, unspec, frames, groups⟩ := M
  simp only [renumber, Mol.mk.injEq]
  refine ⟨map_range_getElem? atoms "", ?_, ?_, trivial, ?_, trivial, ?_, ?_⟩
  · conv => rhs; rw [← List.map_id bonds]
    apply List.map_congr_left
    intro b hb
    obtain ⟨h1, h2⟩ := hw.bonds b hb
    simp [range_getD h1, range_getD h2]
  · rw [← hw.adj_len]
    conv => rhs; rw [← map_range_getElem? adj []]
    apply List.map_congr_left
    intro o ho
    have ho' : o < adj.length := by simpa using ho
    simp only [List.getElem?_eq_getElem ho', Option.getD_some]
    conv => rhs; rw [← List.map_id adj[o]]
    apply List.map_congr_left
    intro p hp
    have := hw.adj _ (List.getElem_mem ho') p hp
    rw [hw.adj_len] at *
    simp [range_getD this]
  · conv => rhs; rw [← List.map_id anchors]
    apply List.map_congr_left
    intro p hp
    simp [range_getD (hw.anchors p hp)]
  · conv => rhs; rw [← List.map_id frames]
    apply List.map_congr_left
    intro p hp
    obtain ⟨hc, hx⟩ := hw.frames p hp
    simp only [range_getD hc, id]
    congr 1
    conv => rhs; rw [← List.map_id p.2]
    apply List.map_congr_left
    intro x hxm
    by_cases hs : isSentinel x
    · simp [hs]
    · simp [hs, range_getD (hx x hxm (by simpa using hs))]
  · conv => rhs; rw [← List.map_id groups]
    apply List.map_congr_left
    intro g hg
    simp only [id]
    congr 1
    conv => rhs; rw [← List.map_id g.atoms]
    apply List.map_congr_left
    intro a ha
    simp [range_getD (hw.groups g hg a ha)]

end Graph
