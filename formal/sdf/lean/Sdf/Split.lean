/-!
# Splitting an SDF stream into records, and resuming

A model of `SdfValidator` (`crates/chematic-mol/src/sdf_validate.rs`) over a
list of lines. A block ends after a terminator (`$$$$`) line; a block of blank
lines is attached to the record before it. `isTerm` and `isBlank` are
arbitrary tests, except that a terminator line is not blank.
-/

namespace Sdf

variable {α : Type} (isTerm isBlank : α → Bool)

/-- Cut the lines after every terminator; the last block may have none. -/
def blocks : List α → List (List α)
  | [] => []
  | x :: xs =>
    if isTerm x then [x] :: blocks xs
    else match blocks xs with
      | [] => [[x]]
      | b :: bs => (x :: b) :: bs

/-- The validator's loop: `held` is the record waiting to see whether blank
text follows it, `pre` the blank text waiting for the next record. -/
def step (held : Option (List α)) (pre : List α) : List (List α) → List (List α)
  | [] =>
    match held with
    | some h => [h ++ pre]
    | none => []
  | b :: bs =>
    if b.all isBlank then
      match held with
      | some h => step (some (h ++ b)) pre bs
      | none => step none (pre ++ b) bs
    else
      match held with
      | some h => h :: step (some (pre ++ b)) [] bs
      | none => step (some (pre ++ b)) [] bs

/-- The source text of each record the validator yields, in order. -/
def records (lines : List α) : List (List α) :=
  step isBlank none [] (blocks isTerm lines)

/-- A block that ends with its only terminator line. -/
def Closed (b : List α) : Prop :=
  ∃ init t, b = init ++ [t] ∧ isTerm t = true ∧ ∀ x ∈ init, isTerm x = false

/-- Lines without a terminator. -/
def Open (t : List α) : Prop := ∀ x ∈ t, isTerm x = false

/-- The records of closed blocks followed by an open tail. -/
def glue (t : List α) : List (List α) → List (List α)
  | [] => if t.all isBlank then [] else [t]
  | [c] => if t.all isBlank then [c ++ t] else [c, t]
  | c :: d :: cs => c :: glue t (d :: cs)

theorem blocks_open {t : List α} (h : Open isTerm t) :
    blocks isTerm t = if t = [] then [] else [t] := by
  induction t with
  | nil => rfl
  | cons x xs ih =>
    have hx : isTerm x = false := h x (by simp)
    have hxs : Open isTerm xs := fun y hy => h y (by simp [hy])
    rw [blocks, ih hxs]
    cases xs <;> simp [hx]

theorem blocks_closed_append {c : List α} (hc : Closed isTerm c) (rest : List α) :
    blocks isTerm (c ++ rest) = c :: blocks isTerm rest := by
  obtain ⟨init, t, rfl, ht, hinit⟩ := hc
  induction init with
  | nil => simp [blocks, ht]
  | cons x xs ih =>
    have hx : isTerm x = false := hinit x (by simp)
    have ih := ih (fun y hy => hinit y (by simp [hy]))
    simp only [List.cons_append, blocks, hx]
    rw [ih]
    simp

theorem blocks_flatten_append {cs : List (List α)} (hcs : ∀ c ∈ cs, Closed isTerm c)
    {t : List α} (ht : Open isTerm t) :
    blocks isTerm (cs.flatten ++ t) = cs ++ if t = [] then [] else [t] := by
  induction cs with
  | nil => simpa using blocks_open isTerm ht
  | cons c cs ih =>
    rw [List.flatten_cons, List.append_assoc,
      blocks_closed_append isTerm (hcs c (by simp)),
      ih (fun d hd => hcs d (by simp [hd]))]
    rfl

/-- Every list of lines is closed blocks followed by an open tail. -/
theorem decompose (lines : List α) :
    ∃ (cs : List (List α)) (t : List α), lines = cs.flatten ++ t ∧ (∀ c ∈ cs, Closed isTerm c) ∧ Open isTerm t := by
  induction lines with
  | nil => exact ⟨[], [], rfl, by simp, by simp [Open]⟩
  | cons x xs ih =>
    obtain ⟨cs, t, hxs, hcs, ht⟩ := ih
    cases hx : isTerm x
    · cases cs with
      | nil =>
        refine ⟨[], x :: t, by simp [hxs], by simp, ?_⟩
        intro y hy
        rcases List.mem_cons.mp hy with rfl | hy
        · exact hx
        · exact ht y hy
      | cons c cs =>
        refine ⟨(x :: c) :: cs, t, by simp [hxs], ?_, ht⟩
        intro d hd
        rcases List.mem_cons.mp hd with rfl | hd
        · obtain ⟨init, l, rfl, hl, hinit⟩ := hcs c (by simp)
          refine ⟨x :: init, l, rfl, hl, ?_⟩
          intro y hy
          rcases List.mem_cons.mp hy with rfl | hy
          · exact hx
          · exact hinit y hy
        · exact hcs d (by simp [hd])
    · refine ⟨[x] :: cs, t, by simp [hxs], ?_, ht⟩
      intro d hd
      rcases List.mem_cons.mp hd with rfl | hd
      · exact ⟨[], x, rfl, hx, by simp⟩
      · exact hcs d hd

variable (hsep : ∀ x, isTerm x = true → isBlank x = false)
include hsep

theorem closed_not_blank {c : List α} (hc : Closed isTerm c) : c.all isBlank = false := by
  obtain ⟨init, t, rfl, ht, _⟩ := hc
  simp [hsep t ht]

theorem step_some {cs : List (List α)} (hcs : ∀ c ∈ cs, Closed isTerm c)
    (t : List α) (h : List α) :
    step isBlank (some h) [] (cs ++ if t = [] then [] else [t]) = glue isBlank t (h :: cs) := by
  induction cs generalizing h with
  | nil =>
    by_cases ht : t = []
    · subst ht; simp [step, glue]
    · cases hb : t.all isBlank <;> simp [ht, step, glue, hb]
  | cons c cs ih =>
    have hc := closed_not_blank isTerm isBlank hsep (hcs c (by simp))
    simp only [List.cons_append, step, hc, glue]
    simp only [Bool.false_eq_true, if_false, List.nil_append]
    rw [ih (fun d hd => hcs d (by simp [hd])) c]

/-- The records of closed blocks and an open tail. -/
theorem records_eq_glue {cs : List (List α)} (hcs : ∀ c ∈ cs, Closed isTerm c)
    {t : List α} (ht : Open isTerm t) :
    records isTerm isBlank (cs.flatten ++ t) = glue isBlank t cs := by
  unfold records
  rw [blocks_flatten_append isTerm hcs ht]
  cases cs with
  | nil =>
    by_cases h : t = []
    · subst h; simp [step, glue]
    · cases hb : t.all isBlank <;> simp [h, step, glue, hb]
  | cons c cs =>
    have hc := closed_not_blank isTerm isBlank hsep (hcs c (by simp))
    simp only [List.cons_append, step, hc]
    rw [List.nil_append]
    exact step_some isTerm isBlank hsep (fun d hd => hcs d (by simp [hd])) t c

omit hsep in
theorem flatten_glue (t : List α) (cs : List (List α)) :
    (glue isBlank t cs = [] ∧ cs = [] ∧ t.all isBlank = true) ∨
      (glue isBlank t cs).flatten = cs.flatten ++ t := by
  induction cs with
  | nil => cases hb : t.all isBlank <;> simp [glue, hb]
  | cons c cs ih =>
    right
    cases cs with
    | nil => cases hb : t.all isBlank <;> simp [glue, hb]
    | cons d ds =>
      rcases ih with ⟨_, h, _⟩ | ih
      · cases h
      · simp [glue, ih]

omit hsep in
theorem drop_glue (t : List α) (cs : List (List α)) (k : Nat) :
    (glue isBlank t cs).drop k = glue isBlank t (cs.drop k) ∨
      (glue isBlank t cs).drop k = [] := by
  induction cs generalizing k with
  | nil =>
    cases k with
    | zero => simp
    | succ k => right; cases hb : t.all isBlank <;> simp [glue, hb]
  | cons c cs ih =>
    cases k with
    | zero => simp
    | succ k =>
      cases cs with
      | nil =>
        cases hb : t.all isBlank
        · cases k with
          | zero => left; simp [glue, hb]
          | succ k => right; simp [glue, hb]
        · right; simp [glue, hb]
      | cons d ds => simpa [glue] using ih k

/-- No byte is lost or repeated: the records are the input, unless the input
is blank and yields none. -/
theorem records_flatten (lines : List α) :
    (records isTerm isBlank lines = [] ∧ lines.all isBlank = true) ∨
      (records isTerm isBlank lines).flatten = lines := by
  obtain ⟨cs, t, hl, hcs, ht⟩ := decompose isTerm lines
  rw [hl, records_eq_glue isTerm isBlank hsep hcs ht]
  rcases flatten_glue isBlank t cs with ⟨h, rfl, hb⟩ | h
  · exact Or.inl ⟨h, by simpa using hb⟩
  · exact Or.inr h

/-- Restarting on the text of the records not yet handled yields them. -/
theorem records_drop (lines : List α) (k : Nat) :
    records isTerm isBlank ((records isTerm isBlank lines).drop k).flatten =
      (records isTerm isBlank lines).drop k := by
  obtain ⟨cs, t, hl, hcs, ht⟩ := decompose isTerm lines
  rw [hl, records_eq_glue isTerm isBlank hsep hcs ht]
  have nil : records isTerm isBlank ([] : List α) = [] := rfl
  rcases drop_glue isBlank t cs k with h | h
  · have hd : ∀ c ∈ cs.drop k, Closed isTerm c := fun c hc => hcs c (List.mem_of_mem_drop hc)
    rw [h]
    rcases flatten_glue isBlank t (cs.drop k) with ⟨h0, _, _⟩ | h0
    · rw [h0]; exact nil
    · rw [h0, records_eq_glue isTerm isBlank hsep hd ht]
  · rw [h]; exact nil

/-- Resuming at the checkpoint after `k` records — the input from the first
line those records do not cover — yields exactly the remaining records. -/
theorem resume_eq (lines : List α) (k : Nat) :
    records isTerm isBlank
        (lines.drop ((records isTerm isBlank lines).take k).flatten.length) =
      (records isTerm isBlank lines).drop k := by
  rcases records_flatten isTerm isBlank hsep lines with ⟨h, _⟩ | h
  · simp [h]
  · have key := records_drop isTerm isBlank hsep lines k
    have split : lines = ((records isTerm isBlank lines).take k).flatten ++
        ((records isTerm isBlank lines).drop k).flatten := by
      rw [← List.flatten_append, List.take_append_drop, h]
    have cut : lines.drop ((records isTerm isBlank lines).take k).flatten.length =
        ((records isTerm isBlank lines).drop k).flatten := by
      conv => lhs; arg 2; rw [split]
      exact List.drop_left
    rw [cut]
    exact key

/-! ## The molecule readers

`SdfReader`, `SdfRecordReader`, `SdfFileReader` and `SdfDataset` take the text
before each terminator and skip it when it is blank. -/

/-- A block or record without its terminator and what follows it. -/
def body (r : List α) : List α := r.takeWhile (fun x => !isTerm x)

/-- What a molecule reader reads from each block it does not skip. -/
def reader (lines : List α) : List (List α) :=
  ((blocks isTerm lines).map (body isTerm)).filter (fun b => !b.all isBlank)

omit hsep in
theorem body_open {t : List α} (h : Open isTerm t) : body isTerm t = t := by
  induction t with
  | nil => rfl
  | cons x xs ih =>
    have hx : isTerm x = false := h x (by simp)
    have := ih (fun y hy => h y (by simp [hy]))
    unfold body at this ⊢
    simp [List.takeWhile, hx, this]

omit hsep in
theorem body_closed_append {c : List α} (hc : Closed isTerm c) (t : List α) :
    body isTerm (c ++ t) = body isTerm c := by
  obtain ⟨init, l, rfl, hl, hinit⟩ := hc
  induction init with
  | nil => simp [body, hl]
  | cons x xs ih =>
    have hx : isTerm x = false := hinit x (by simp)
    have := ih (fun y hy => hinit y (by simp [hy]))
    unfold body at this ⊢
    simp only [List.cons_append, List.takeWhile, hx, Bool.not_false]
    rw [this]

/-- The molecule readers see the validator's records: each record's text
before its terminator, except those that are blank there. -/
theorem reader_eq_records (lines : List α) :
    reader isTerm isBlank lines =
      ((records isTerm isBlank lines).map (body isTerm)).filter (fun b => !b.all isBlank) := by
  obtain ⟨cs, t, hl, hcs, ht⟩ := decompose isTerm lines
  rw [hl, records_eq_glue isTerm isBlank hsep hcs ht]
  unfold reader
  rw [blocks_flatten_append isTerm hcs ht]
  clear hl
  induction cs with
  | nil =>
    by_cases h : t = []
    · subst h; simp [glue]
    · cases hb : t.all isBlank <;>
        simp [h, glue, hb, body_open isTerm ht]
  | cons c cs ih =>
    have hc := hcs c (by simp)
    cases cs with
    | nil =>
      cases hb : t.all isBlank
      · have h : t ≠ [] := fun e => by rw [e] at hb; simp at hb
        simp [h, glue, hb]
      · by_cases h : t = []
        · subst h; simp [glue]
        · simp only [glue, hb, if_true, h, if_false, List.map_cons, List.map_nil,
            List.cons_append, List.nil_append, body_closed_append isTerm hc,
            body_open isTerm ht]
          simp [List.filter_cons, hb]
    | cons d ds =>
      have := ih (fun e he => hcs e (by simp [he]))
      simp only [glue, List.cons_append, List.map_cons, List.filter_cons] at this ⊢
      rw [this]

end Sdf
