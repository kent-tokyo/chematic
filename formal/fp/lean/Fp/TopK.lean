/-!
# Top-k selection and ranking

A hit is `(index, score key)`. Rust `compare_rank` orders hits by score
descending, then database index ascending: `Before x y`. With distinct
indices this is a strict total order, so the ranked list of a set of hits is
unique (`sorted_unique`).

The model ranks by insertion sort (`rank`) and keeps the first `k`
(`topK`). Three facts tie it to Rust:

* `topK_perm`: the result depends only on the set of hits, not on the order
  in which they were found, so visiting candidates population by population
  (`PopulationSortedFingerprintIndex`) gives the same answer as visiting
  them in database order.
* `bounded_eq_topK`: keeping only the best `k` after each insertion (the
  bounded `BinaryHeap` in `search_fp_threshold` and `small_top_k`) gives the
  same `k` hits as ranking everything first (`rank_top_k`:
  `select_nth_unstable_by` then sort).
* `rank_of_sorted`: a list already in rank order is its own ranking; used by
  the threshold-1.0 path, which returns equal-score hits in index order.
-/

namespace Fp

abbrev Hit := Nat × Nat

/-- Rust `compare_rank(x, y) == Less`. -/
def Before (x y : Hit) : Prop := y.2 < x.2 ∨ (x.2 = y.2 ∧ x.1 < y.1)

instance (x y : Hit) : Decidable (Before x y) := by unfold Before; infer_instance

theorem Before.irrefl (x : Hit) : ¬ Before x x := by unfold Before; omega

theorem Before.asymm {x y : Hit} (h : Before x y) : ¬ Before y x := by
  unfold Before at *; omega

theorem Before.total {x y : Hit} (h : x.1 ≠ y.1) : Before x y ∨ Before y x := by
  unfold Before; omega

theorem Before.trans {x y z : Hit} (h1 : Before x y) (h2 : Before y z) : Before x z := by
  unfold Before at *; omega

/-- Insert `x` after every hit ranked before it. -/
def insertRank (x : Hit) : List Hit → List Hit
  | [] => [x]
  | y :: l => if Before y x then y :: insertRank x l else x :: y :: l

def rank : List Hit → List Hit
  | [] => []
  | x :: l => insertRank x (rank l)

def topK (k : Nat) (l : List Hit) : List Hit := (rank l).take k

theorem perm_insertRank (x : Hit) : ∀ l, (insertRank x l).Perm (x :: l)
  | [] => List.Perm.refl _
  | y :: l => by
    unfold insertRank
    split
    · exact ((perm_insertRank x l).cons y).trans (List.Perm.swap x y l)
    · exact List.Perm.refl _

theorem perm_rank : ∀ l, (rank l).Perm l
  | [] => List.Perm.refl _
  | x :: l => (perm_insertRank x _).trans ((perm_rank l).cons x)

theorem sorted_insertRank (x : Hit) : ∀ l, List.Pairwise Before l →
    (∀ y ∈ l, y.1 ≠ x.1) → List.Pairwise Before (insertRank x l)
  | [], _, _ => List.pairwise_singleton _ _
  | y :: l, hs, hd => by
    have hyl := List.pairwise_cons.mp hs
    unfold insertRank
    split
    · rename_i hyx
      refine List.pairwise_cons.mpr ⟨?_, sorted_insertRank x l hyl.2
        (fun z hz => hd z (by simp [hz]))⟩
      intro z hz
      rcases List.mem_cons.mp ((perm_insertRank x l).mem_iff.mp hz) with rfl | hz
      · exact hyx
      · exact hyl.1 z hz
    · rename_i hyx
      have hxy : Before x y := by
        rcases Before.total (hd y (by simp)).symm with h | h
        · exact h
        · exact absurd h hyx
      refine List.pairwise_cons.mpr ⟨?_, hs⟩
      intro z hz
      rcases List.mem_cons.mp hz with rfl | hz
      · exact hxy
      · exact Before.trans hxy (hyl.1 z hz)

theorem sorted_rank : ∀ l : List Hit, (l.map Prod.fst).Nodup → List.Pairwise Before (rank l)
  | [], _ => List.Pairwise.nil
  | x :: l, hn => by
    have hn' := List.nodup_cons.mp hn
    apply sorted_insertRank x _ (sorted_rank l hn'.2)
    intro y hy he
    apply hn'.1
    rw [List.mem_map]
    exact ⟨y, (perm_rank l).mem_iff.mp hy, he⟩

/-- Two lists in rank order with the same elements are equal. -/
theorem sorted_unique : ∀ {l₁ l₂ : List Hit}, List.Pairwise Before l₁ →
    List.Pairwise Before l₂ → l₁.Perm l₂ → l₁ = l₂
  | [], l₂, _, _, hp => List.Perm.nil_eq hp
  | x :: l₁, [], _, _, hp => absurd hp.symm (by simp)
  | x :: l₁, y :: l₂, h₁, h₂, hp => by
    have h₁' := List.pairwise_cons.mp h₁
    have h₂' := List.pairwise_cons.mp h₂
    have hxy : x = y := by
      have hy : y ∈ x :: l₁ := hp.symm.mem_iff.mp (by simp)
      have hx : x ∈ y :: l₂ := hp.mem_iff.mp (by simp)
      rcases List.mem_cons.mp hy with h | hy
      · exact h.symm
      · rcases List.mem_cons.mp hx with h | hx
        · exact h
        · exact absurd (h₂'.1 x hx) (Before.asymm (h₁'.1 y hy))
    subst hxy
    rw [sorted_unique h₁'.2 h₂'.2 (List.Perm.cons_inv hp)]

/-- **Ranking does not depend on the order the hits were found in.** -/
theorem topK_perm (k : Nat) {l₁ l₂ : List Hit} (hp : l₁.Perm l₂)
    (hn : (l₁.map Prod.fst).Nodup) : topK k l₁ = topK k l₂ := by
  have hn₂ : (l₂.map Prod.fst).Nodup := (hp.map Prod.fst).nodup_iff.mp hn
  unfold topK
  rw [sorted_unique (sorted_rank l₁ hn) (sorted_rank l₂ hn₂)
    ((perm_rank l₁).trans (hp.trans (perm_rank l₂).symm))]

theorem rank_of_sorted {l : List Hit} (hs : List.Pairwise Before l)
    (hn : (l.map Prod.fst).Nodup) : rank l = l :=
  sorted_unique (sorted_rank l hn) hs (perm_rank l)

/-- Rust sorts the heap's contents at the end; they are already in order. -/
theorem rank_topK (k : Nat) {l : List Hit} (hn : (l.map Prod.fst).Nodup) :
    rank (topK k l) = topK k l := by
  have hs : List.Sublist (topK k l) (rank l) := List.take_sublist _ _
  apply rank_of_sorted (List.Pairwise.sublist hs (sorted_rank l hn))
  exact (hs.map Prod.fst).nodup (((perm_rank l).map Prod.fst).nodup_iff.mpr hn)

theorem take_insertRank (x : Hit) : ∀ (k : Nat) (l : List Hit),
    ((insertRank x (l.take k)).take k) = (insertRank x l).take k
  | 0, l => by simp
  | k + 1, [] => by simp [insertRank]
  | k + 1, y :: l => by
    simp only [List.take_succ_cons, insertRank]
    split
    · simp only [List.take_succ_cons, take_insertRank x k l]
    · simp only [List.take_succ_cons]
      cases k with
      | zero => simp
      | succ k =>
        simp only [List.take_succ_cons, List.take_take]
        rw [Nat.min_eq_left (Nat.le_succ k)]

/-- Keep the best `k` after each insertion (the bounded heap). -/
def bounded (k : Nat) : List Hit → List Hit
  | [] => []
  | x :: l => (insertRank x (bounded k l)).take k

/-- **Bounded selection returns the same hits as full ranking.** -/
theorem bounded_eq_topK (k : Nat) : ∀ l, bounded k l = topK k l
  | [] => by simp [bounded, topK, rank]
  | x :: l => by
    simp only [bounded, topK, rank, bounded_eq_topK k l]
    exact take_insertRank x k (rank l)

end Fp
