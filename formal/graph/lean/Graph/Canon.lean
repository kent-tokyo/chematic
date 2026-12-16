/-!
# Canonical SMILES: isomorphism certificates

A labelled graph has atom labels (`atoms[i]`, a code for element, charge,
hydrogens, isotope and aromatic flag) and labelled bonds `(u, v, label)`
(undirected, except dative bonds). `IsIso G H f` says `f` maps the atoms of `G` one-to-one onto
those of `H`, keeps every atom label, and carries the bonds of `G` exactly
onto the bonds of `H` (as a multiset of undirected labelled bonds).

`checkIso` is the executable check (bond lists are compared after
normalising and sorting); `checkIso_sound` proves it implies `IsIso`.

For canonical SMILES the harness writes `s = canonical_smiles(G)`, parses
`s` back to `P`, and gives both maps from the writer's atom order: `G → P`
and `P → G`. `iso_trans` then gives the statement used for every pair of
inputs with the same string: **if two molecules' canonical SMILES parse to
the same graph `P` and their certificates check, the molecules are
isomorphic** (`sameCanon_iso`). Equal canonical strings therefore never
merge different molecules (in the labels modelled here; stereo is not
modelled). That isomorphic inputs always get the same string is the other
half, tested (not proved) by writing many renumberings of each molecule.
-/
namespace Graph.Canon

/-- A labelled undirected bond: atoms `u`, `v` and a bond label. -/
abbrev LBond := Nat × Nat × Nat

structure LGraph where
  atoms : List Nat
  bonds : List LBond

/-- Labels from 100 up are directed bonds (dative `->`): kept as written.
Other bonds are undirected: endpoints in increasing order. -/
def norm (b : LBond) : LBond :=
  if 100 ≤ b.2.2 ∨ b.1 ≤ b.2.1 then b else (b.2.1, b.1, b.2.2)

def mapBond (f : Nat → Nat) (b : LBond) : LBond := (f b.1, f b.2.1, b.2.2)

/-- Lexicographic order on bond keys, for sorting. -/
def le (x y : LBond) : Bool :=
  x.1 < y.1 || (x.1 == y.1 && (x.2.1 < y.2.1 || (x.2.1 == y.2.1 && x.2.2 ≤ y.2.2)))

/-- The bond multiset of `G` relabelled by `f`. -/
def keys (f : Nat → Nat) (bs : List LBond) : List LBond := bs.map (norm ∘ mapBond f)

structure IsIso (G H : LGraph) (f : Nat → Nat) : Prop where
  len : G.atoms.length = H.atoms.length
  range : ∀ i < G.atoms.length, f i < H.atoms.length
  inj : ∀ i < G.atoms.length, ∀ j < G.atoms.length, f i = f j → i = j
  label : ∀ i < G.atoms.length, H.atoms[f i]? = G.atoms[i]?
  bonds : (keys f G.bonds).Perm (keys id H.bonds)

def checkIso (G H : LGraph) (f : Nat → Nat) : Bool :=
  let n := G.atoms.length
  n == H.atoms.length &&
    (List.range n).all (fun i => decide (f i < n) && H.atoms[f i]? == G.atoms[i]?) &&
    (List.range n).all (fun i => (List.range n).all fun j => f i != f j || i == j) &&
    (keys f G.bonds).mergeSort le == (keys id H.bonds).mergeSort le

theorem checkIso_sound {G H : LGraph} {f : Nat → Nat} (h : checkIso G H f = true) :
    IsIso G H f := by
  simp only [checkIso, Bool.and_eq_true, beq_iff_eq, List.all_eq_true, List.mem_range,
    decide_eq_true_eq, Bool.or_eq_true, bne_iff_ne, ne_eq] at h
  obtain ⟨⟨⟨hlen, hlab⟩, hinj⟩, hsort⟩ := h
  refine ⟨hlen, fun i hi => hlen ▸ (hlab i hi).1, fun i hi j hj hij => ?_,
    fun i hi => (hlab i hi).2, ?_⟩
  · rcases hinj i hi j hj with h | h
    · exact absurd hij h
    · exact h
  · have h1 := List.mergeSort_perm (keys f G.bonds) le
    have h2 := List.mergeSort_perm (keys id H.bonds) le
    rw [hsort] at h1
    exact h1.symm.trans h2

theorem norm_map_norm (g : Nat → Nat) (b : LBond) :
    norm (mapBond g (norm b)) = norm (mapBond g b) := by
  obtain ⟨u, v, l⟩ := b
  simp only [norm, mapBond]
  by_cases hl : 100 ≤ l
  · simp [hl]
  by_cases huv : u ≤ v
  · simp [huv]
  · simp only [hl, huv, false_or, ↓reduceIte]
    by_cases h1 : g v ≤ g u <;> by_cases h2 : g u ≤ g v <;> simp [h1, h2] <;> omega

theorem keys_id_keys (g : Nat → Nat) (bs : List LBond) :
    (keys id bs).map (norm ∘ mapBond g) = keys g bs := by
  simp only [keys, List.map_map]
  congr 1
  funext b
  simp only [Function.comp, mapBond, id]
  exact norm_map_norm g b

theorem keys_keys (f g : Nat → Nat) (bs : List LBond) :
    (keys f bs).map (norm ∘ mapBond g) = keys (g ∘ f) bs := by
  simp only [keys, List.map_map]
  congr 1
  funext b
  simp only [Function.comp]
  rw [norm_map_norm]
  rfl

/-- Isomorphisms compose. -/
theorem iso_trans {G H K : LGraph} {f g : Nat → Nat} (h1 : IsIso G H f) (h2 : IsIso H K g) :
    IsIso G K (g ∘ f) := by
  refine ⟨h1.len.trans h2.len, fun i hi => h2.range _ (h1.range i hi),
    fun i hi j hj hij => h1.inj i hi j hj (h2.inj _ (h1.range i hi) _ (h1.range j hj) hij),
    fun i hi => ?_, ?_⟩
  · simp only [Function.comp]
    rw [h2.label _ (h1.range i hi), h1.label i hi]
  · have p := h1.bonds.map (norm ∘ mapBond g)
    rw [keys_keys, keys_id_keys] at p
    exact p.trans h2.bonds

/-- **Same canonical graph, same molecule.** If `G` and `H` have checked
certificates to the same parsed canonical graph `P` (`G → P`, and `P → H`),
then `G` and `H` are isomorphic. -/
theorem sameCanon_iso {G H P : LGraph} {f g : Nat → Nat}
    (hG : checkIso G P f = true) (hH : checkIso P H g = true) : IsIso G H (g ∘ f) :=
  iso_trans (checkIso_sound hG) (checkIso_sound hH)

end Graph.Canon
