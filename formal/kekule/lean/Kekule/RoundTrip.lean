import Kekule.Spec
/-!
# Aromatize → kekulize round trip: valence-preserving bond assignment

A molecule in Kekulé form (`before`: every bond has an integer order) is
aromatized and kekulized again (`after`). Each bond records its order before,
whether aromaticity perception marked it aromatic, and its order after.

`checkRoundTrip` is the executable check run on every Rust round trip:

* a bond not marked aromatic keeps its order;
* an aromatic bond was single or double before and is single or double after;
* every atom keeps its hydrogen count and charge, and the sum of the orders of
  its bonds (its valence) is the same before and after;
* before, no atom has two aromatic double bonds.

`roundTrip_sound`: if the check passes, the valence of every atom is
unchanged, and the aromatic double bonds after the round trip are a Kekulé
assignment (`IsKekule`, the specification of `Spec.lean`) of the aromatic
bonds that gives a double bond to **exactly** the atoms that had an aromatic
double bond before. In other words the round trip only moves aromatic double
bonds around rings; it never adds, drops or re-homes a double bond.
-/

namespace Kekule.RoundTrip

open Kekule

/-- One bond of the round trip. Orders are integers (1 single, 2 double, ...). -/
structure RBond where
  u : Nat
  v : Nat
  before : Nat
  arom : Bool
  after : Nat

def RBond.edge (b : RBond) : Edge := (b.u, b.v)

/-- Sum of the orders `f` of the bonds at atom `v` (its valence from bonds). -/
def val (f : RBond → Nat) : List RBond → Nat → Nat
  | [], _ => 0
  | b :: bs, v => (if touches b.edge v then f b else 0) + val f bs v

/-- Number of aromatic bonds at atom `v` whose order `f` is double. -/
def dbl (f : RBond → Nat) : List RBond → Nat → Nat
  | [], _ => 0
  | b :: bs, v => (if touches b.edge v && b.arom && f b == 2 then 1 else 0) + dbl f bs v

/-- The aromatic bonds. -/
def aromEdges (bs : List RBond) : List Edge := (bs.filter (·.arom)).map RBond.edge

/-- The aromatic bonds that are double after the round trip. -/
def doubles (bs : List RBond) : List Edge :=
  (bs.filter (fun b => b.arom && b.after == 2)).map RBond.edge

def bondOk (b : RBond) : Bool :=
  if b.arom then (b.before == 1 || b.before == 2) && (b.after == 1 || b.after == 2)
  else b.after == b.before

def atomsOf (bs : List RBond) : List Nat := bs.flatMap fun b => [b.u, b.v]

/-- The executable check. `hB`/`hA` are hydrogen counts and `cB`/`cA` charges
per atom, before and after. -/
def checkRoundTrip (bs : List RBond) (hB hA : List Nat) (cB cA : List Int) : Bool :=
  bs.all bondOk && hB == hA && cB == cA &&
    (atomsOf bs).all (fun v => val RBond.before bs v == val RBond.after bs v) &&
    (atomsOf bs).all (fun v => dbl RBond.before bs v ≤ 1)

/-! ## Lemmas -/

theorem val_dbl (bs : List RBond) (hok : ∀ b ∈ bs, bondOk b = true) (v : Nat) :
    val RBond.after bs v + dbl RBond.before bs v = val RBond.before bs v + dbl RBond.after bs v := by
  induction bs with
  | nil => rfl
  | cons b bs ih =>
    have hb := hok b (List.mem_cons_self ..)
    have ih := ih fun c hc => hok c (List.mem_cons_of_mem _ hc)
    simp only [val, dbl]
    by_cases ht : touches b.edge v = true
    · cases ha : b.arom
      · simp only [bondOk, ha, Bool.false_eq_true, ↓reduceIte, beq_iff_eq] at hb
        simp only [ht, Bool.and_false, ↓reduceIte, hb]
        omega
      · simp only [bondOk, ha, ↓reduceIte, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hb
        simp only [ht, Bool.and_self, Bool.true_and, beq_iff_eq, ↓reduceIte]
        rcases hb with ⟨h1 | h1, h2 | h2⟩ <;> simp [h1, h2] <;> omega
    · simp only [ht, Bool.false_eq_true, ↓reduceIte, Bool.false_and]
      omega

theorem not_touch_zero (f : RBond → Nat) (bs : List RBond) (v : Nat)
    (h : ∀ b ∈ bs, touches b.edge v = false) : val f bs v = 0 ∧ dbl f bs v = 0 := by
  induction bs with
  | nil => exact ⟨rfl, rfl⟩
  | cons b bs ih =>
    have ih := ih fun c hc => h c (List.mem_cons_of_mem _ hc)
    have hb := h b (List.mem_cons_self ..)
    simp [val, dbl, hb, ih.1, ih.2]

theorem touch_mem_atoms {bs : List RBond} {b : RBond} (hb : b ∈ bs) {v : Nat}
    (h : touches b.edge v = true) : v ∈ atomsOf bs := by
  simp only [atomsOf, List.mem_flatMap]
  refine ⟨b, hb, ?_⟩
  simp only [touches, RBond.edge, Bool.or_eq_true, beq_iff_eq] at h
  rcases h with h | h <;> simp [h]

theorem dbl_pos_touch {f : RBond → Nat} {bs : List RBond} {v : Nat} (h : 1 ≤ dbl f bs v) :
    ∃ b ∈ bs, touches b.edge v = true ∧ b.arom = true ∧ f b = 2 := by
  induction bs with
  | nil => simp [dbl] at h
  | cons b bs ih =>
    simp only [dbl] at h
    by_cases hc : (touches b.edge v && b.arom && f b == 2) = true
    · simp only [Bool.and_eq_true, beq_iff_eq] at hc
      exact ⟨b, List.mem_cons_self .., hc.1.1, hc.1.2, hc.2⟩
    · simp only [hc, Bool.false_eq_true, ↓reduceIte, Nat.zero_add] at h
      obtain ⟨c, hc, h⟩ := ih h
      exact ⟨c, List.mem_cons_of_mem _ hc, h⟩

theorem dbl_pos_of_mem {bs : List RBond} {b : RBond} (hb : b ∈ bs) {v : Nat}
    (ht : touches b.edge v = true) (ha : b.arom = true) (h2 : b.after = 2) :
    1 ≤ dbl RBond.after bs v := by
  induction bs with
  | nil => simp at hb
  | cons c bs ih =>
    simp only [dbl]
    rcases List.mem_cons.mp hb with rfl | hb
    · simp [ht, ha, h2]
    · have := ih hb
      omega

theorem mem_doubles {bs : List RBond} {e : Edge} :
    e ∈ doubles bs ↔ ∃ b ∈ bs, b.arom = true ∧ b.after = 2 ∧ b.edge = e := by
  simp [doubles, List.mem_map, List.mem_filter, and_assoc]

theorem doubles_pairwise : ∀ (bs : List RBond), (∀ v, dbl RBond.after bs v ≤ 1) →
    (doubles bs).Pairwise (fun e f => disj e f = true)
  | [], _ => by simp [doubles]
  | b :: bs, h => by
    have hrest : ∀ v, dbl RBond.after bs v ≤ 1 := fun v => by
      have := h v
      simp only [dbl] at this
      omega
    have ih := doubles_pairwise bs hrest
    by_cases hb : (b.arom && b.after == 2) = true
    · have hd : doubles (b :: bs) = b.edge :: doubles bs := by
        simp [doubles, hb]
      rw [hd, List.pairwise_cons]
      refine ⟨fun f hf => ?_, ih⟩
      simp only [Bool.and_eq_true, beq_iff_eq] at hb
      cases hdis : disj b.edge f
      · exfalso
        simp only [disj, Bool.and_eq_false_iff, Bool.not_eq_false'] at hdis
        obtain ⟨c, hc, hca, hc2, rfl⟩ := mem_doubles.mp hf
        have key : ∀ w, touches c.edge w = true → touches b.edge w = true → False := by
          intro w hcw hbw
          have h1 := dbl_pos_of_mem hc hcw hca hc2
          have h2 := h w
          simp only [dbl, hbw, hb.1, hb.2, Bool.and_self, beq_self_eq_true, ↓reduceIte] at h2
          omega
        rcases hdis with h' | h'
        · exact key _ h' (by simp [touches, RBond.edge])
        · exact key _ h' (by simp [touches, RBond.edge])
      · rfl
    · have hd : doubles (b :: bs) = doubles bs := by
        simp only [doubles, List.filter_cons]
        simp [hb]
      rw [hd]
      exact ih

/-! ## Soundness -/

/-- **A passing round trip preserves every valence and only moves aromatic
double bonds**: non-aromatic bonds keep their order, hydrogen counts,
charges and bond-order sums are unchanged at every atom, and the aromatic
double bonds after the round trip form a Kekulé assignment of the aromatic
bonds that covers exactly the atoms that had an aromatic double bond before. -/
theorem roundTrip_sound {bs : List RBond} {hB hA : List Nat} {cB cA : List Int}
    (h : checkRoundTrip bs hB hA cB cA = true) :
    (∀ b ∈ bs, b.arom = false → b.after = b.before) ∧
    hA = hB ∧ cA = cB ∧
    (∀ v, val RBond.after bs v = val RBond.before bs v) ∧
    (∀ S : List Nat, (∀ v ∈ S, 1 ≤ dbl RBond.before bs v) →
      IsKekule (aromEdges bs) S (doubles bs)) ∧
    (∀ e ∈ doubles bs, ∀ v, touches e v = true → 1 ≤ dbl RBond.before bs v) := by
  simp only [checkRoundTrip, Bool.and_eq_true, List.all_eq_true, beq_iff_eq,
    decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨hok, hH⟩, hC⟩, hval⟩, hle⟩ := h
  have hvd := val_dbl bs hok
  -- Off the bonds' atoms everything is zero.
  have off : ∀ v, v ∉ atomsOf bs → ∀ f : RBond → Nat, val f bs v = 0 ∧ dbl f bs v = 0 :=
    fun v hv f => not_touch_zero f bs v fun b hb => by
      cases ht : touches b.edge v
      · rfl
      · exact absurd (touch_mem_atoms hb ht) hv
  have hvalAll : ∀ v, val RBond.after bs v = val RBond.before bs v := fun v => by
    by_cases hv : v ∈ atomsOf bs
    · exact (hval v hv).symm
    · rw [(off v hv _).1, (off v hv _).1]
  have hdbl : ∀ v, dbl RBond.after bs v = dbl RBond.before bs v := fun v => by
    have := hvd v
    have := hvalAll v
    omega
  have hle' : ∀ v, dbl RBond.after bs v ≤ 1 := fun v => by
    rw [hdbl]
    by_cases hv : v ∈ atomsOf bs
    · exact hle v hv
    · rw [(off v hv _).2]; omega
  refine ⟨fun b hb ha => ?_, hH.symm, hC.symm, hvalAll, fun S hS => ⟨?_, doubles_pairwise bs hle', ?_⟩,
    fun e he v ht => ?_⟩
  · have := hok b hb
    simpa [bondOk, ha] using this
  · intro e he
    obtain ⟨b, hb, ha, _, rfl⟩ := mem_doubles.mp he
    exact List.mem_map.mpr ⟨b, List.mem_filter.mpr ⟨hb, by simp [ha]⟩, rfl⟩
  · intro v hv
    have h1 : 1 ≤ dbl RBond.after bs v := by rw [hdbl]; exact hS v hv
    obtain ⟨b, hb, ht, ha, h2⟩ := dbl_pos_touch h1
    exact ⟨b.edge, mem_doubles.mpr ⟨b, hb, ha, h2, rfl⟩, ht⟩
  · obtain ⟨b, hb, ha, h2, rfl⟩ := mem_doubles.mp he
    rw [← hdbl]
    exact dbl_pos_of_mem hb ht ha h2

end Kekule.RoundTrip
