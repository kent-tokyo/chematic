/-!
# Index remapping after deleting one slot, and after filtering a list

These are the two index maps every chematic graph edit uses:

* `dropRemap k`: old index → new index after deleting position `k` from a
  list (atom removal, bond removal). Rust: `atom_remap_after_removal`, and the
  `old.cmp(&removed)` matches in `remove_bond`.
* `keepRemap p l`: old index → new index after `l.filter p` (the bonds that
  survive an atom removal). Rust: the `bond_remap` table built by
  `remap_bonds_after_atom_removal` / `with_atom_removed`.

The theorems say what a caller relies on: the maps are injective, order
preserving, onto the new index range, and — the property metadata remapping
needs — the element at the new index is the element that was at the old index.
-/

namespace Graph

/-- Old → new index after deleting slot `k`. -/
def dropRemap (k i : Nat) : Option Nat :=
  if i < k then some i else if i = k then none else some (i - 1)

theorem dropRemap_none_iff (k i : Nat) : dropRemap k i = none ↔ i = k := by
  unfold dropRemap; split <;> (try split) <;> simp_all <;> omega

theorem dropRemap_inj {k i i' j : Nat} (h : dropRemap k i = some j)
    (h' : dropRemap k i' = some j) : i = i' := by
  unfold dropRemap at h h'
  split at h <;> split at h' <;> (try split at h) <;> (try split at h') <;>
    simp_all <;> omega

theorem dropRemap_mono {k i i' j j' : Nat} (h : dropRemap k i = some j)
    (h' : dropRemap k i' = some j') (hlt : i < i') : j < j' := by
  unfold dropRemap at h h'
  split at h <;> split at h' <;> (try split at h) <;> (try split at h') <;>
    simp_all <;> omega

/-- Survivors of a list of length `n` land in `[0, n - 1)`. -/
theorem dropRemap_lt {k i j n : Nat} (hk : k < n) (hi : i < n)
    (h : dropRemap k i = some j) : j < n - 1 := by
  unfold dropRemap at h
  split at h <;> (try split at h) <;> simp_all <;> omega

/-- Every new index has exactly one old preimage. -/
theorem dropRemap_onto {k j n : Nat} (hk : k < n) (hj : j < n - 1) :
    ∃ i, i < n ∧ dropRemap k i = some j := by
  by_cases h : j < k
  · exact ⟨j, by omega, by simp [dropRemap, h]⟩
  · refine ⟨j + 1, by omega, ?_⟩
    simp only [dropRemap]
    rw [if_neg (by omega), if_neg (by omega)]
    simp

/-- The element at the new index is the element that was at the old index. -/
theorem getElem?_eraseIdx_dropRemap {α} (l : List α) {k i j : Nat}
    (h : dropRemap k i = some j) : (l.eraseIdx k)[j]? = l[i]? := by
  rw [List.getElem?_eraseIdx]
  unfold dropRemap at h
  split at h
  · rename_i hlt
    simp only [Option.some.injEq] at h; subst h
    simp [hlt]
  · split at h
    · simp at h
    · simp at h; subst h
      rw [if_neg (by omega)]
      congr 1; omega

/-- Old → new index after `l.filter p`; `none` for dropped elements. -/
def keepRemap {α} (p : α → Bool) (l : List α) (i : Nat) : Option Nat :=
  match l[i]? with
  | some x => if p x then some ((l.take i).countP p) else none
  | none => none

theorem keepRemap_cons_zero {α} (p : α → Bool) (x : α) (l : List α) :
    keepRemap p (x :: l) 0 = if p x then some 0 else none := by
  simp [keepRemap]

theorem keepRemap_cons_succ {α} (p : α → Bool) (x : α) (l : List α) (i : Nat) :
    keepRemap p (x :: l) (i + 1) =
      (keepRemap p l i).map (fun j => if p x then j + 1 else j) := by
  unfold keepRemap
  simp only [List.getElem?_cons_succ, List.take_succ_cons, List.countP_cons]
  cases l[i]? with
  | none => simp
  | some y => by_cases hy : p y <;> by_cases hx : p x <;> simp [hx, hy]

/-- The element at the new index is the element that was at the old index. -/
theorem getElem?_filter_keepRemap {α} (p : α → Bool) (l : List α) {i j : Nat}
    (h : keepRemap p l i = some j) : (l.filter p)[j]? = l[i]? := by
  induction l generalizing i j with
  | nil => simp [keepRemap] at h
  | cons x xs ih =>
    cases i with
    | zero =>
      rw [keepRemap_cons_zero] at h
      by_cases hx : p x
      · simp only [hx, if_true, Option.some.injEq] at h; subst h
        simp [hx]
      · simp [hx] at h
    | succ i =>
      rw [keepRemap_cons_succ] at h
      cases hk : keepRemap p xs i with
      | none => simp [hk] at h
      | some j' =>
        simp only [hk, Option.map_some, Option.some.injEq] at h
        have := ih hk
        subst h
        by_cases hx : p x <;> simp [hx, this]

/-- Only kept elements get a new index. -/
theorem keepRemap_some {α} (p : α → Bool) (l : List α) {i j : Nat}
    (h : keepRemap p l i = some j) : ∃ x, l[i]? = some x ∧ p x = true := by
  unfold keepRemap at h
  cases hx : l[i]? with
  | none => simp [hx] at h
  | some x => simp only [hx] at h; split at h <;> simp_all

/-- Every kept element gets a new index. -/
theorem keepRemap_isSome {α} (p : α → Bool) (l : List α) {i : Nat} {x : α}
    (hx : l[i]? = some x) (hp : p x = true) : (keepRemap p l i).isSome := by
  simp [keepRemap, hx, hp]

theorem keepRemap_inj {α} (p : α → Bool) (l : List α) {i i' j : Nat}
    (h : keepRemap p l i = some j) (h' : keepRemap p l i' = some j) : i = i' := by
  induction l generalizing i i' j with
  | nil => simp [keepRemap] at h
  | cons x xs ih =>
    cases i <;> cases i' <;>
      simp only [keepRemap_cons_zero, keepRemap_cons_succ] at h h'
    · rfl
    · rename_i i'
      cases hk : keepRemap p xs i' <;> simp [hk] at h'
      by_cases hx : p x <;> simp [hx] at h h' <;> omega
    · rename_i i
      cases hk : keepRemap p xs i <;> simp [hk] at h
      by_cases hx : p x <;> simp [hx] at h h' <;> omega
    · rename_i i i'
      cases hk : keepRemap p xs i <;> cases hk' : keepRemap p xs i' <;>
        simp [hk, hk'] at h h'
      rename_i a b
      have : a = b := by by_cases hx : p x <;> simp_all <;> omega
      subst this
      simp [ih hk hk']

end Graph
