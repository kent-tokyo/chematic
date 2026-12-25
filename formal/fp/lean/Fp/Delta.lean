/-!
# Delta replay of the dynamic fingerprint index

Model of `DynamicFingerprintIndex::write_delta` and `apply_delta`
(`crates/chematic-fp/src/search/dynamic_delta.rs`). An index is its slots in
stable-ID order (ID, live flag, fingerprint) and the next ID. A delta carries
the new next ID, the IDs deleted, the IDs pruned by compaction and the slots
appended.

Not modelled: the byte format, the two checksums, the size limits and the
derived popcounts and buckets. `α` is the fingerprint.
-/

namespace Fp.Delta

variable {α : Type}

structure Slot (α : Type) where
  id : Nat
  live : Bool
  fp : α
  deriving DecidableEq, Repr, Inhabited

structure Index (α : Type) where
  slots : List (Slot α)
  next : Nat
  deriving DecidableEq, Repr

structure Delta (α : Type) where
  next : Nat
  deleted : List Nat
  pruned : List Nat
  added : List (Slot α)
  deriving DecidableEq, Repr

/-- IDs strictly increase along the slots. -/
def Sorted (l : List (Slot α)) : Prop := l.Pairwise (fun x y => x.id < y.id)

/-- The invariant every index keeps: IDs increase and stay below `next`. -/
def WF (i : Index α) : Prop := Sorted i.slots ∧ ∀ s ∈ i.slots, s.id < i.next

variable [DecidableEq α]

/-- The comparison loop of `write_delta`: walk the base slots against the
target slots and collect deleted IDs, pruned IDs and appended slots. `nb` is
the base's next ID. -/
def walk (nb : Nat) : List (Slot α) → List (Slot α) →
    Option (List Nat × List Nat × List (Slot α))
  | [], ts =>
    match ts with
    | [] => some ([], [], [])
    | t :: _ => if t.id < nb then none else some ([], [], ts)
  | b :: bs, [] =>
    (walk nb bs []).map fun (d, p, a) => (if b.live then b.id :: d else d, b.id :: p, a)
  | b :: bs, t :: ts =>
    if t.id < b.id then none
    else if t.id = b.id then
      if t.fp = b.fp ∧ (b.live = true ∨ t.live = false) then
        (walk nb bs ts).map fun (d, p, a) =>
          (if b.live && !t.live then b.id :: d else d, p, a)
      else none
    else
      (walk nb bs (t :: ts)).map fun (d, p, a) =>
        (if b.live then b.id :: d else d, b.id :: p, a)

/-- `write_delta`: the delta from `base` to `target`, or `none` where Rust
refuses. -/
def diff (base target : Index α) : Option (Delta α) :=
  if base.next ≤ target.next then
    (walk base.next base.slots target.slots).map fun (d, p, a) => ⟨target.next, d, p, a⟩
  else none

/-- What one base slot becomes under a delta. -/
def step (deleted pruned : List Nat) (s : Slot α) : Option (Slot α) :=
  if s.id ∈ pruned then none
  else some { s with live := s.live && !decide (s.id ∈ deleted) }

/-- The checks of `apply_delta` on a parsed delta. -/
def Valid (base : Index α) (d : Delta α) : Prop :=
  base.next ≤ d.next ∧
  d.deleted.Pairwise (· < ·) ∧
  (∀ i ∈ d.deleted, ∃ s ∈ base.slots, s.id = i ∧ s.live = true) ∧
  d.pruned.Pairwise (· < ·) ∧
  (∀ i ∈ d.pruned, ∃ s ∈ base.slots, s.id = i ∧ (s.live = true → i ∈ d.deleted)) ∧
  Sorted d.added ∧
  (∀ a ∈ d.added, base.next ≤ a.id ∧ a.id < d.next)

instance (base : Index α) (d : Delta α) : Decidable (Valid base d) := by
  unfold Valid Sorted; infer_instance

/-- `apply_delta`: the new index, or `none` where Rust refuses. -/
def apply (base : Index α) (d : Delta α) : Option (Index α) :=
  if Valid base d then
    some ⟨base.slots.filterMap (step d.deleted d.pruned) ++ d.added, d.next⟩
  else none

/-- `target` can be reached from `base` by deleting, compacting and appending:
the next ID does not go back, and every target slot with an old ID is that
base slot with the same fingerprint and not revived. -/
def Extends (base target : Index α) : Prop :=
  base.next ≤ target.next ∧
  ∀ t ∈ target.slots, t.id < base.next →
    ∃ b ∈ base.slots, b.id = t.id ∧ b.fp = t.fp ∧ (t.live = true → b.live = true)

omit [DecidableEq α] in
theorem step_id {del pr : List Nat} {s s' : Slot α} (h : step del pr s = some s') :
    s'.id = s.id ∧ s'.fp = s.fp ∧ (s'.live = true → s.live = true) := by
  unfold step at h
  split at h
  · cases h
  · cases h
    refine ⟨rfl, rfl, ?_⟩
    simp only [Bool.and_eq_true]
    exact fun h => h.1

omit [DecidableEq α] in
theorem step_congr {del del' pr pr' : List Nat} {s : Slot α}
    (hd : s.id ∈ del ↔ s.id ∈ del') (hp : s.id ∈ pr ↔ s.id ∈ pr') :
    step del pr s = step del' pr' s := by
  unfold step
  simp only [hp, decide_eq_decide.mpr hd]

omit [DecidableEq α] in
theorem filterMap_step_congr {del del' pr pr' : List Nat} {l : List (Slot α)}
    (h : ∀ s ∈ l, (s.id ∈ del ↔ s.id ∈ del') ∧ (s.id ∈ pr ↔ s.id ∈ pr')) :
    l.filterMap (step del pr) = l.filterMap (step del' pr') := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    have hx := h x (by simp)
    simp only [List.filterMap_cons, step_congr hx.1 hx.2,
      ih (fun s hs => h s (List.mem_cons_of_mem _ hs))]

omit [DecidableEq α] in
theorem sorted_cons {x : Slot α} {l : List (Slot α)} (h : Sorted (x :: l)) :
    (∀ y ∈ l, x.id < y.id) ∧ Sorted l := List.pairwise_cons.mp h

/-- What a successful comparison loop returns. -/
structure Good (nb : Nat) (bs ts : List (Slot α)) (d p : List Nat) (a : List (Slot α)) :
    Prop where
  rebuild : ts = bs.filterMap (step d p) ++ a
  delSorted : d.Pairwise (· < ·)
  delLive : ∀ i ∈ d, ∃ s ∈ bs, s.id = i ∧ s.live = true
  prSorted : p.Pairwise (· < ·)
  prGone : ∀ i ∈ p, ∃ s ∈ bs, s.id = i ∧ (s.live = true → i ∈ d)
  addSorted : Sorted a
  addNew : ∀ x ∈ a, nb ≤ x.id ∧ x ∈ ts

omit [DecidableEq α] in
theorem good_nil {nb : Nat} {ts : List (Slot α)} (ht : Sorted ts)
    (h : ∀ x ∈ ts, nb ≤ x.id) : Good nb [] ts [] [] ts where
  rebuild := by simp
  delSorted := .nil
  delLive := by simp
  prSorted := .nil
  prGone := by simp
  addSorted := ht
  addNew x hx := ⟨h x hx, hx⟩

omit [DecidableEq α] in
/-- A base slot that is gone from the target: pruned, and deleted if live. -/
theorem good_prune {nb : Nat} {b : Slot α} {bs ts : List (Slot α)} {d p : List Nat}
    {a : List (Slot α)} (hbs : Sorted (b :: bs)) (g : Good nb bs ts d p a) :
    Good nb (b :: bs) ts (if b.live then b.id :: d else d) (b.id :: p) a := by
  have hlt := (sorted_cons hbs).1
  have dmem : ∀ i ∈ d, b.id < i := by
    intro i hi
    obtain ⟨s, hs, rfl, _⟩ := g.delLive i hi
    exact hlt s hs
  have pmem : ∀ i ∈ p, b.id < i := by
    intro i hi
    obtain ⟨s, hs, rfl, _⟩ := g.prGone i hi
    exact hlt s hs
  have sub : ∀ i, i ∈ d → i ∈ (if b.live then b.id :: d else d) := by
    intro i hi; split <;> simp [hi]
  refine ⟨?_, ?_, ?_, ?_, ?_, g.addSorted, g.addNew⟩
  · have h1 : step (if b.live then b.id :: d else d) (b.id :: p) b = none := by simp [step]
    have h2 : bs.filterMap (step (if b.live then b.id :: d else d) (b.id :: p))
        = bs.filterMap (step d p) := by
      apply filterMap_step_congr
      intro s hs
      have hne : s.id ≠ b.id := by have := hlt s hs; omega
      constructor
      · split <;> simp [hne]
      · simp [hne]
    simp only [List.filterMap_cons, h1, h2]
    exact g.rebuild
  · split
    · exact List.pairwise_cons.mpr ⟨dmem, g.delSorted⟩
    · exact g.delSorted
  · intro i hi
    split at hi
    · rename_i hl
      rcases List.mem_cons.mp hi with rfl | hi
      · exact ⟨b, by simp, rfl, hl⟩
      · obtain ⟨s, hs, h⟩ := g.delLive i hi
        exact ⟨s, List.mem_cons_of_mem _ hs, h⟩
    · obtain ⟨s, hs, h⟩ := g.delLive i hi
      exact ⟨s, List.mem_cons_of_mem _ hs, h⟩
  · exact List.pairwise_cons.mpr ⟨pmem, g.prSorted⟩
  · intro i hi
    rcases List.mem_cons.mp hi with rfl | hi
    · refine ⟨b, by simp, rfl, fun hl => ?_⟩
      simp [hl]
    · obtain ⟨s, hs, hid, h⟩ := g.prGone i hi
      exact ⟨s, List.mem_cons_of_mem _ hs, hid, fun hl => sub i (h hl)⟩

omit [DecidableEq α] in
/-- A base slot kept in the target, possibly deleted. -/
theorem good_keep {nb : Nat} {b t : Slot α} {bs ts : List (Slot α)} {d p : List Nat}
    {a : List (Slot α)} (hbs : Sorted (b :: bs)) (hid : t.id = b.id) (hfp : t.fp = b.fp)
    (hlive : b.live = true ∨ t.live = false) (g : Good nb bs ts d p a) :
    Good nb (b :: bs) (t :: ts) (if b.live && !t.live then b.id :: d else d) p a := by
  have hlt := (sorted_cons hbs).1
  have dmem : ∀ i ∈ d, b.id < i := by
    intro i hi
    obtain ⟨s, hs, rfl, _⟩ := g.delLive i hi
    exact hlt s hs
  have sub : ∀ i, i ∈ d → i ∈ (if b.live && !t.live then b.id :: d else d) := by
    intro i hi; split <;> simp [hi]
  have bnp : b.id ∉ p := by
    intro hi
    obtain ⟨s, hs, h, _⟩ := g.prGone _ hi
    have := hlt s hs; omega
  have bnd : b.id ∉ d := by
    intro hi; have := dmem _ hi; omega
  refine ⟨?_, ?_, ?_, g.prSorted, ?_, g.addSorted, ?_⟩
  · have h1 : step (if b.live && !t.live then b.id :: d else d) p b = some t := by
      have hb : (b.live && !decide (b.id ∈ (if b.live && !t.live then b.id :: d else d)))
          = t.live := by
        cases hbl : b.live <;> cases htl : t.live <;> simp_all
      unfold step
      rw [if_neg bnp, hb]
      cases t; cases b; simp_all
    have h2 : bs.filterMap (step (if b.live && !t.live then b.id :: d else d) p)
        = bs.filterMap (step d p) := by
      apply filterMap_step_congr
      intro s hs
      have hne : s.id ≠ b.id := by have := hlt s hs; omega
      refine ⟨?_, Iff.rfl⟩
      split <;> simp [hne]
    simp only [List.filterMap_cons, h1, h2, List.cons_append]
    rw [← g.rebuild]
  · split
    · exact List.pairwise_cons.mpr ⟨dmem, g.delSorted⟩
    · exact g.delSorted
  · intro i hi
    split at hi
    · rename_i hl
      rcases List.mem_cons.mp hi with rfl | hi
      · simp only [Bool.and_eq_true] at hl
        exact ⟨b, by simp, rfl, hl.1⟩
      · obtain ⟨s, hs, h⟩ := g.delLive i hi
        exact ⟨s, List.mem_cons_of_mem _ hs, h⟩
    · obtain ⟨s, hs, h⟩ := g.delLive i hi
      exact ⟨s, List.mem_cons_of_mem _ hs, h⟩
  · intro i hi
    obtain ⟨s, hs, hsid, h⟩ := g.prGone i hi
    exact ⟨s, List.mem_cons_of_mem _ hs, hsid, fun hl => sub i (h hl)⟩
  · intro x hx
    obtain ⟨h1, h2⟩ := g.addNew x hx
    exact ⟨h1, List.mem_cons_of_mem _ h2⟩

theorem walk_good {nb : Nat} : ∀ {bs ts : List (Slot α)} {d p : List Nat} {a : List (Slot α)},
    Sorted bs → Sorted ts → walk nb bs ts = some (d, p, a) → Good nb bs ts d p a := by
  intro bs
  induction bs with
  | nil =>
    intro ts d p a _ ht h
    cases ts with
    | nil => simp [walk] at h; obtain ⟨rfl, rfl, rfl⟩ := h; exact good_nil ht (by simp)
    | cons t ts =>
      simp only [walk] at h
      split at h
      · cases h
      · rename_i hlt
        cases h
        refine good_nil ht (fun x hx => ?_)
        rcases List.mem_cons.mp hx with rfl | hx
        · omega
        · have := (sorted_cons ht).1 x hx; omega
  | cons b bs ih =>
    intro ts d p a hbs ht h
    have hbs' := (sorted_cons hbs).2
    cases ts with
    | nil =>
      simp only [walk, Option.map_eq_some_iff] at h
      obtain ⟨⟨d', p', a'⟩, hw, he⟩ := h
      cases he
      exact good_prune hbs (ih hbs' ht hw)
    | cons t ts =>
      simp only [walk] at h
      split at h
      · cases h
      · split at h
        · rename_i hid
          split at h
          · rename_i hc
            simp only [Option.map_eq_some_iff] at h
            obtain ⟨⟨d', p', a'⟩, hw, he⟩ := h
            cases he
            exact good_keep hbs hid hc.1 hc.2 (ih hbs' (sorted_cons ht).2 hw)
          · cases h
        · simp only [Option.map_eq_some_iff] at h
          obtain ⟨⟨d', p', a'⟩, hw, he⟩ := h
          cases he
          exact good_prune hbs (ih hbs' ht hw)

theorem diff_some {base target : Index α} {d : Delta α} (hb : WF base) (ht : WF target)
    (h : diff base target = some d) :
    base.next ≤ target.next ∧ d.next = target.next ∧
      Good base.next base.slots target.slots d.deleted d.pruned d.added := by
  unfold diff at h
  split at h
  · rename_i hn
    simp only [Option.map_eq_some_iff] at h
    obtain ⟨⟨dl, pr, ad⟩, hw, rfl⟩ := h
    exact ⟨hn, rfl, walk_good hb.1 ht.1 hw⟩
  · cases h

/-- A delta written from `base` to `target` applies to `base` and gives
exactly `target`. -/
theorem apply_diff {base target : Index α} {d : Delta α} (hb : WF base) (ht : WF target)
    (h : diff base target = some d) : apply base d = some target := by
  obtain ⟨hn, hnext, g⟩ := diff_some hb ht h
  have hv : Valid base d := by
    refine ⟨by omega, g.delSorted, g.delLive, g.prSorted, g.prGone, g.addSorted, fun x hx => ?_⟩
    obtain ⟨h1, h2⟩ := g.addNew x hx
    exact ⟨h1, hnext ▸ ht.2 x h2⟩
  unfold apply
  rw [if_pos hv]
  congr 1
  cases target
  simp only at hnext g ⊢
  rw [hnext, ← g.rebuild]

omit [DecidableEq α] in
/-- Whatever delta `apply_delta` accepts, corrupted or hand-made included, the
result keeps the index invariant. -/
theorem apply_wf {base t : Index α} {d : Delta α} (hb : WF base)
    (h : apply base d = some t) : WF t := by
  unfold apply at h
  split at h
  · rename_i hv
    cases h
    obtain ⟨hn, _, _, _, _, has, haw⟩ := hv
    have old : ∀ x ∈ base.slots.filterMap (step d.deleted d.pruned), x.id < base.next := by
      intro x hx
      obtain ⟨s, hs, he⟩ := List.mem_filterMap.mp hx
      rw [(step_id he).1]; exact hb.2 s hs
    constructor
    · refine List.pairwise_append.mpr ⟨?_, has, fun x hx y hy => ?_⟩
      · refine List.Pairwise.filterMap _ (fun x y hxy x' hx' y' hy' => ?_) hb.1
        rw [(step_id hx').1, (step_id hy').1]; exact hxy
      · have := old x hx
        have := (haw y hy).1
        omega
    · intro x hx
      rcases List.mem_append.mp hx with hx | hx
      · have := old x hx; simp only; omega
      · exact (haw x hx).2
  · cases h

omit [DecidableEq α] in
/-- Applying any accepted delta never changes a fingerprint, never revives a
deleted slot and never reuses an old ID. -/
theorem apply_extends {base t : Index α} {d : Delta α}
    (h : apply base d = some t) : Extends base t := by
  unfold apply at h
  split at h
  · rename_i hv
    cases h
    obtain ⟨hn, _, _, _, _, _, haw⟩ := hv
    refine ⟨hn, fun x hx hlt => ?_⟩
    rcases List.mem_append.mp hx with hx | hx
    · obtain ⟨s, hs, he⟩ := List.mem_filterMap.mp hx
      obtain ⟨h1, h2, h3⟩ := step_id he
      exact ⟨s, hs, h1.symm, h2.symm, h3⟩
    · have := (haw x hx).1; omega
  · cases h

theorem walk_complete {nb : Nat} : ∀ {bs ts : List (Slot α)}, Sorted bs → Sorted ts →
    (∀ b ∈ bs, b.id < nb) →
    (∀ t ∈ ts, t.id < nb → ∃ b ∈ bs, b.id = t.id ∧ b.fp = t.fp ∧
      (t.live = true → b.live = true)) →
    (walk nb bs ts).isSome = true := by
  intro bs
  induction bs with
  | nil =>
    intro ts _ _ _ h
    cases ts with
    | nil => simp [walk]
    | cons t ts =>
      simp only [walk]
      split
      · rename_i hlt
        obtain ⟨b, hb, _⟩ := h t (by simp) hlt
        cases hb
      · rfl
  | cons b bs ih =>
    intro ts hbs ht hnb h
    have hbs' := (sorted_cons hbs).2
    have hlt := (sorted_cons hbs).1
    have hnb' : ∀ x ∈ bs, x.id < nb := fun x hx => hnb x (List.mem_cons_of_mem _ hx)
    cases ts with
    | nil =>
      simp only [walk, Option.isSome_map]
      exact ih hbs' ht hnb' (by simp)
    | cons t ts =>
      have htl := (sorted_cons ht).1
      -- No target ID is below the current base ID.
      have low : ∀ x ∈ t :: ts, b.id ≤ x.id := by
        intro x hx
        have hbn := hnb b (by simp)
        have key : ¬ t.id < b.id := by
          intro hc
          obtain ⟨s, hs, hid, _⟩ := h t (by simp) (by omega)
          rcases List.mem_cons.mp hs with rfl | hs
          · omega
          · have := hlt s hs; omega
        rcases List.mem_cons.mp hx with rfl | hx
        · omega
        · have := htl x hx; omega
      have hle := low t (by simp)
      simp only [walk]
      rw [if_neg (by omega)]
      split
      · rename_i hid
        have hm : t.fp = b.fp ∧ (b.live = true ∨ t.live = false) := by
          have hbn := hnb b (by simp)
          obtain ⟨s, hs, hsid, hfp, hl⟩ := h t (by simp) (by omega)
          rcases List.mem_cons.mp hs with rfl | hs
          · refine ⟨hfp.symm, ?_⟩
            cases htl' : t.live
            · exact Or.inr rfl
            · exact Or.inl (hl htl')
          · have := hlt s hs; omega
        rw [if_pos hm, Option.isSome_map]
        refine ih hbs' (sorted_cons ht).2 hnb' (fun x hx hx' => ?_)
        obtain ⟨s, hs, hsid, hrest⟩ := h x (List.mem_cons_of_mem _ hx) hx'
        rcases List.mem_cons.mp hs with rfl | hs
        · have := htl x hx; omega
        · exact ⟨s, hs, hsid, hrest⟩
      · rename_i hne
        rw [Option.isSome_map]
        refine ih hbs' ht hnb' (fun x hx hx' => ?_)
        obtain ⟨s, hs, hsid, hrest⟩ := h x hx hx'
        rcases List.mem_cons.mp hs with rfl | hs
        · have : t.id ≤ x.id := by
            rcases List.mem_cons.mp hx with rfl | hx
            · omega
            · have := htl x hx; omega
          omega
        · exact ⟨s, hs, hsid, hrest⟩

/-- `write_delta` succeeds exactly when the target can be expressed as
changes to the base. -/
theorem diff_isSome_iff {base target : Index α} (hb : WF base) (ht : WF target) :
    (diff base target).isSome = true ↔ Extends base target := by
  constructor
  · intro h
    obtain ⟨d, hd⟩ := Option.isSome_iff_exists.mp h
    exact apply_extends (apply_diff hb ht hd)
  · intro h
    unfold diff
    rw [if_pos h.1, Option.isSome_map]
    exact walk_complete hb.1 ht.1 hb.2 h.2

end Fp.Delta
