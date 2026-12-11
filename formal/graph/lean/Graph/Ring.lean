/-!
# Ring atoms (`[R]` / `[!R]`)

On a simple undirected graph of `n` atoms, an atom is a ring atom when some
simple cycle passes through it. `OnCycle` states this with a simple path
`p` (listed from its far end back to the atom): at least three distinct
atoms, consecutive atoms bonded, and the far end bonded back to the atom.

`onCycle` decides it by growing every simple path from the atom along bonds
(depth-first, at most `n` atoms). `onCycle_iff` proves the two agree, so it
is a ground truth for what `[R]` should accept and `[!R]` reject.
-/
namespace Graph.Ring

def adj (bonds : List (Nat × Nat)) (x y : Nat) : Bool :=
  bonds.any fun e => (e.1 == x && e.2 == y) || (e.1 == y && e.2 == x)

theorem adj_comm (bonds : List (Nat × Nat)) (x y : Nat) : adj bonds x y = adj bonds y x := by
  unfold adj; congr 1; funext e; rw [Bool.or_comm]

/-- Consecutive atoms are bonded. -/
def Linked (bonds : List (Nat × Nat)) : List Nat → Prop
  | a :: b :: rest => adj bonds a b = true ∧ Linked bonds (b :: rest)
  | _ => True

theorem linked_suffix {bonds : List (Nat × Nat)} :
    ∀ (s p : List Nat), Linked bonds (s ++ p) → Linked bonds p
  | [], _, h => h
  | [_], [], _ => trivial
  | [_], _ :: _, h => h.2
  | _ :: b :: s, p, h => linked_suffix (b :: s) p h.2

structure IsPath (n : Nat) (bonds : List (Nat × Nat)) (p : List Nat) : Prop where
  nodup : p.Nodup
  range : ∀ x ∈ p, x < n
  linked : Linked bonds p

def OnCycle (n : Nat) (bonds : List (Nat × Nat)) (v : Nat) : Prop :=
  ∃ p, IsPath n bonds p ∧ 3 ≤ p.length ∧ p.getLast? = some v ∧ adj bonds (p.headD 0) v = true

def nbrs (n : Nat) (bonds : List (Nat × Nat)) (x : Nat) : List Nat :=
  (List.range n).filter (adj bonds x)

/-- All simple paths extending `p` (newest atom first) by at most `k` atoms. -/
def grow (n : Nat) (bonds : List (Nat × Nat)) : Nat → List Nat → List (List Nat)
  | 0, p => [p]
  | k + 1, p => p :: ((nbrs n bonds (p.headD 0)).filter fun w => decide (w ∉ p)).flatMap
      fun w => grow n bonds k (w :: p)

theorem isPath_suffix {n bonds} {s p : List Nat} (h : IsPath n bonds (s ++ p)) : IsPath n bonds p :=
  ⟨h.nodup.sublist (List.sublist_append_right s p),
   fun x hx => h.range x (List.mem_append_right s hx), linked_suffix s p h.linked⟩

theorem isPath_cons {n bonds} {w : Nat} {p : List Nat} (hp : IsPath n bonds p) (hne : p ≠ [])
    (hw : w ∈ nbrs n bonds (p.headD 0)) (hfresh : w ∉ p) : IsPath n bonds (w :: p) := by
  simp only [nbrs, List.mem_filter, List.mem_range] at hw
  refine ⟨List.nodup_cons.mpr ⟨hfresh, hp.nodup⟩, ?_, ?_⟩
  · intro x hx
    rcases List.mem_cons.mp hx with rfl | hx
    · exact hw.1
    · exact hp.range x hx
  · cases p with
    | nil => exact absurd rfl hne
    | cons a rest => exact ⟨by rw [adj_comm]; simpa using hw.2, hp.linked⟩

theorem mem_grow {n bonds} :
    ∀ (k : Nat) (p q : List Nat), IsPath n bonds p → p ≠ [] →
      (q ∈ grow n bonds k p ↔ ∃ s, q = s ++ p ∧ s.length ≤ k ∧ IsPath n bonds q)
  | 0, p, q, hp, _ => by
    simp only [grow, List.mem_singleton, Nat.le_zero, List.length_eq_zero_iff]
    constructor
    · rintro rfl; exact ⟨[], rfl, rfl, hp⟩
    · rintro ⟨s, rfl, rfl, -⟩; rfl
  | k + 1, p, q, hp, hne => by
    simp only [grow, List.mem_cons, List.mem_flatMap, List.mem_filter, decide_eq_true_eq]
    constructor
    · rintro (rfl | ⟨w, ⟨hw, hfresh⟩, hq⟩)
      · exact ⟨[], rfl, Nat.zero_le _, hp⟩
      · obtain ⟨s, rfl, hs, hq'⟩ :=
          (mem_grow k (w :: p) q (isPath_cons hp hne hw hfresh) (List.cons_ne_nil _ _)).mp hq
        exact ⟨s ++ [w], by simp, by simp; omega, hq'⟩
    · rintro ⟨s, rfl, hs, hq⟩
      rcases List.eq_nil_or_concat s with rfl | ⟨s', w, rfl⟩
      · left; rfl
      · right
        have hq' : IsPath n bonds (s' ++ w :: p) := by simpa using hq
        have hwp : IsPath n bonds (w :: p) := isPath_suffix hq'
        have hfresh : w ∉ p := (List.nodup_cons.mp hwp.nodup).1
        have hw : w ∈ nbrs n bonds (p.headD 0) := by
          simp only [nbrs, List.mem_filter, List.mem_range]
          refine ⟨hwp.range w List.mem_cons_self, ?_⟩
          cases p with
          | nil => exact absurd rfl hne
          | cons a rest => rw [adj_comm]; exact hwp.linked.1
        refine ⟨w, ⟨hw, hfresh⟩, ?_⟩
        exact (mem_grow k (w :: p) _ hwp (List.cons_ne_nil _ _)).mpr
          ⟨s', by simp, by simp at hs; omega, hq⟩

/-- A list of distinct atoms below `n` has at most `n` entries. -/
theorem length_le_of_nodup : ∀ (n : Nat) (l : List Nat), l.Nodup → (∀ x ∈ l, x < n) → l.length ≤ n
  | 0, [], _, _ => Nat.le_refl _
  | 0, x :: _, _, h => absurd (h x List.mem_cons_self) (Nat.not_lt_zero _)
  | n + 1, l, hn, h => by
    have hsplit := List.length_eq_countP_add_countP (fun x => x == n) (l := l)
    have hone : l.countP (fun x => x == n) ≤ 1 := by
      have := List.Nodup.count (a := n) hn
      rw [List.count] at this
      split at this <;> omega
    have hrest : (l.filter fun x => !(x == n)).length ≤ n := by
      apply length_le_of_nodup n
      · exact hn.sublist List.filter_sublist
      · intro x hx
        simp only [List.mem_filter, Bool.not_eq_true', beq_eq_false_iff_ne] at hx
        have := h x hx.1
        omega
    rw [List.countP_eq_length_filter] at hsplit hone
    have h1 : (l.filter fun x => !(x == n)).length = l.countP (fun x => !(x == n)) :=
      (List.countP_eq_length_filter).symm
    have h2 : l.countP (fun a => decide ¬(a == n) = true) = l.countP (fun x => !(x == n)) := by
      congr 1; funext a; cases a == n <;> rfl
    omega

def closes (bonds : List (Nat × Nat)) (v : Nat) (p : List Nat) : Bool :=
  decide (3 ≤ p.length) && adj bonds (p.headD 0) v

/-- Depth-first search over `grow` that stops at the first closing path. -/
def search (n : Nat) (bonds : List (Nat × Nat)) (v : Nat) : Nat → List Nat → Bool
  | 0, p => closes bonds v p
  | k + 1, p => closes bonds v p ||
      ((nbrs n bonds (p.headD 0)).filter fun w => decide (w ∉ p)).any
        fun w => search n bonds v k (w :: p)

theorem search_eq (n : Nat) (bonds : List (Nat × Nat)) (v : Nat) :
    ∀ k p, search n bonds v k p = (grow n bonds k p).any (closes bonds v)
  | 0, p => by simp [search, grow]
  | k + 1, p => by
    simp only [search, grow, List.any_cons, List.any_flatMap]
    congr 1
    exact List.any_congr rfl fun w => search_eq n bonds v k (w :: p)

def onCycle (n : Nat) (bonds : List (Nat × Nat)) (v : Nat) : Bool :=
  decide (v < n) && search n bonds v n [v]

/-- **The executable check decides ring membership.** -/
theorem onCycle_iff (n : Nat) (bonds : List (Nat × Nat)) (v : Nat) :
    onCycle n bonds v = true ↔ OnCycle n bonds v := by
  simp only [onCycle, search_eq, closes, Bool.and_eq_true, decide_eq_true_eq, List.any_eq_true]
  constructor
  · rintro ⟨hv, p, hp, hlen, hadj⟩
    have hv1 : IsPath n bonds [v] := ⟨by simp, by simpa using hv, trivial⟩
    obtain ⟨s, rfl, -, hpath⟩ := (mem_grow n [v] p hv1 (List.cons_ne_nil _ _)).mp hp
    exact ⟨_, hpath, hlen, by simp, hadj⟩
  · rintro ⟨p, hpath, hlen, hlast, hadj⟩
    obtain ⟨s, rfl⟩ : ∃ s, p = s ++ [v] := by
      rcases List.eq_nil_or_concat p with rfl | ⟨s, w, rfl⟩
      · simp at hlast
      · simp at hlast; exact ⟨s, by rw [hlast]; simp⟩
    have hv : v < n := hpath.range v (by simp)
    have hv1 : IsPath n bonds [v] := ⟨by simp, by simpa using hv, trivial⟩
    have hlen' := length_le_of_nodup n _ hpath.nodup hpath.range
    refine ⟨hv, s ++ [v], (mem_grow n [v] _ hv1 (List.cons_ne_nil _ _)).mpr
      ⟨s, rfl, by simp at hlen'; omega, hpath⟩, hlen, hadj⟩

end Graph.Ring
