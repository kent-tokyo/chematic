/-!
# Bit vectors, populations and the 128-bit parity fold

A fingerprint is modeled as a list of bits. `pop` is the population
(`popcount`), `inter` the intersection count (`intersection_popcount`),
`dist` the Hamming distance (popcount of the XOR).

Rust `BitVec2048::parity_fold_128` XORs the sixteen 128-bit blocks of a
fingerprint into one 128-bit value. Here a fingerprint is the concatenation
of its blocks (`List.flatten`) and `fold w` XORs blocks of width `w`.

* `dist_add_inter`: `dist a b + 2 · inter a b = pop a + pop b`, so an
  intersection of at least `m` means a distance of at most `q + p - 2m`.
* `fold_dist_le`: the distance of the folds never exceeds the distance of the
  fingerprints. A candidate whose fold distance is above `q + p - 2m`
  therefore has intersection below `m` and cannot pass.
* `pop_eq_inter_iff`: equal populations and an intersection equal to both
  means equal fingerprints (used by the threshold-1.0 path).
-/

namespace Fp

abbrev Bits := List Bool

def pop (a : Bits) : Nat := a.countP id

def bxor (a b : Bits) : Bits := List.zipWith (fun x y => x != y) a b

def inter (a b : Bits) : Nat := pop (List.zipWith (· && ·) a b)

def dist (a b : Bits) : Nat := pop (bxor a b)

@[simp] theorem pop_nil : pop [] = 0 := rfl
@[simp] theorem pop_cons (x : Bool) (a : Bits) : pop (x :: a) = pop a + (if x then 1 else 0) := by
  cases x <;> simp [pop]

theorem dist_add_inter : ∀ {a b : Bits}, a.length = b.length →
    dist a b + 2 * inter a b = pop a + pop b
  | [], [], _ => rfl
  | x :: a, y :: b, h => by
    have ih := dist_add_inter (a := a) (b := b) (by simpa using h)
    unfold dist inter bxor at *
    cases x <;> cases y <;> simp [List.zipWith] at * <;> omega

theorem inter_le_left : ∀ (a b : Bits), inter a b ≤ pop a
  | [], _ => by simp [inter]
  | _ :: _, [] => by simp [inter, pop]
  | x :: a, y :: b => by
    have := inter_le_left a b
    unfold inter at *
    cases x <;> cases y <;> simp [List.zipWith] at * <;> omega

theorem inter_comm : ∀ (a b : Bits), inter a b = inter b a
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | x :: a, y :: b => by
    have := inter_comm a b
    unfold inter at *
    cases x <;> cases y <;> simp [List.zipWith] at * <;> omega

theorem inter_le_right (a b : Bits) : inter a b ≤ pop b := by
  rw [inter_comm]; exact inter_le_left b a

theorem pop_bxor_le : ∀ (a b : Bits), pop (bxor a b) ≤ pop a + pop b
  | [], _ => by simp [bxor]
  | _ :: _, [] => by simp [bxor]
  | x :: a, y :: b => by
    have := pop_bxor_le a b
    unfold bxor at *
    cases x <;> cases y <;> simp [List.zipWith] at * <;> omega

theorem length_bxor {a b : Bits} (h : a.length = b.length) : (bxor a b).length = a.length := by
  simp [bxor, h]

/-- XOR of two XORs, regrouped. -/
theorem bxor_bxor_bxor : ∀ {a b c d : Bits}, a.length = b.length → c.length = d.length →
    a.length = c.length → bxor (bxor a b) (bxor c d) = bxor (bxor a c) (bxor b d)
  | [], [], [], [], _, _, _ => rfl
  | x :: a, y :: b, z :: c, w :: d, h1, h2, h3 => by
    have ih := bxor_bxor_bxor (a := a) (b := b) (c := c) (d := d)
      (by simpa using h1) (by simpa using h2) (by simpa using h3)
    unfold bxor at *
    simp only [List.zipWith, ih, List.cons.injEq, and_true]
    cases x <;> cases y <;> cases z <;> cases w <;> rfl

theorem bxor_zero : ∀ (a : Bits), bxor a (List.replicate a.length false) = a
  | [] => rfl
  | x :: a => by
    have := bxor_zero a
    unfold bxor at *
    simp [List.replicate, this]

/-- XOR of blocks of width `w` (`parity_fold_128` with `w = 128`). -/
def fold (w : Nat) : List Bits → Bits
  | [] => List.replicate w false
  | b :: bs => bxor b (fold w bs)

theorem length_fold (w : Nat) : ∀ (bs : List Bits), (∀ b ∈ bs, b.length = w) →
    (fold w bs).length = w
  | [], _ => by simp [fold]
  | b :: bs, h => by
    simp only [fold]
    rw [length_bxor] <;> simp_all [length_fold w bs]

/-- The XOR of two folds is the fold of the blockwise XOR. -/
theorem bxor_fold (w : Nat) : ∀ (A B : List Bits), A.length = B.length →
    (∀ b ∈ A, b.length = w) → (∀ b ∈ B, b.length = w) →
    bxor (fold w A) (fold w B) = fold w (List.zipWith bxor A B)
  | [], [], _, _, _ => by
    simpa [fold] using bxor_zero (List.replicate w false)
  | a :: A, b :: B, hl, hA, hB => by
    have hA' : ∀ x ∈ A, x.length = w := fun x hx => hA x (by simp [hx])
    have hB' : ∀ x ∈ B, x.length = w := fun x hx => hB x (by simp [hx])
    have ha := hA a (by simp); have hb := hB b (by simp)
    simp only [fold, List.zipWith]
    rw [bxor_bxor_bxor (by rw [ha, length_fold w A hA']) (by rw [hb, length_fold w B hB'])
      (by rw [ha, hb]),
      bxor_fold w A B (by simpa using hl) hA' hB']

theorem pop_fold_le (w : Nat) : ∀ (C : List Bits), pop (fold w C) ≤ (C.map pop).sum
  | [] => by simp [fold, pop]
  | c :: C => by
    simp only [fold, List.map, List.sum_cons]
    exact Nat.le_trans (pop_bxor_le _ _) (Nat.add_le_add_left (pop_fold_le w C) _)

theorem pop_append (a b : Bits) : pop (a ++ b) = pop a + pop b := by
  simp [pop, List.countP_append]

theorem bxor_append {a b c d : Bits} (h : a.length = b.length) :
    bxor (a ++ c) (b ++ d) = bxor a b ++ bxor c d := by
  unfold bxor; exact List.zipWith_append h

theorem dist_flatten (w : Nat) : ∀ (A B : List Bits), A.length = B.length →
    (∀ b ∈ A, b.length = w) → (∀ b ∈ B, b.length = w) →
    dist A.flatten B.flatten = ((List.zipWith bxor A B).map pop).sum
  | [], [], _, _, _ => by simp [dist, bxor]
  | a :: A, b :: B, hl, hA, hB => by
    have hA' : ∀ x ∈ A, x.length = w := fun x hx => hA x (by simp [hx])
    have hB' : ∀ x ∈ B, x.length = w := fun x hx => hB x (by simp [hx])
    have ha := hA a (by simp); have hb := hB b (by simp)
    have ih := dist_flatten w A B (by simpa using hl) hA' hB'
    unfold dist at ih ⊢
    simp only [List.flatten_cons, List.zipWith, List.map, List.sum_cons]
    rw [bxor_append (by rw [ha, hb]), pop_append, ih]

/-- **The parity fold never overestimates the Hamming distance.** -/
theorem fold_dist_le (w : Nat) (A B : List Bits) (hl : A.length = B.length)
    (hA : ∀ b ∈ A, b.length = w) (hB : ∀ b ∈ B, b.length = w) :
    dist (fold w A) (fold w B) ≤ dist A.flatten B.flatten := by
  unfold dist
  rw [bxor_fold w A B hl hA hB]
  have := dist_flatten w A B hl hA hB
  unfold dist at this
  rw [this]
  exact pop_fold_le w _

/-- Equal populations and a full intersection mean equal fingerprints. -/
theorem eq_of_inter : ∀ {a b : Bits}, a.length = b.length →
    inter a b = pop a → inter a b = pop b → a = b
  | [], [], _, _, _ => rfl
  | x :: a, y :: b, hl, h1, h2 => by
    have hl' : a.length = b.length := by simpa using hl
    have la := inter_le_left a b
    have lb := inter_le_right a b
    unfold inter at h1 h2 la lb
    cases x <;> cases y <;> simp [List.zipWith] at h1 h2 ⊢ <;>
      first
      | omega
      | exact eq_of_inter hl' (by unfold inter; omega) (by unfold inter; omega)

theorem inter_self : ∀ (a : Bits), inter a a = pop a
  | [] => rfl
  | x :: a => by
    have := inter_self a
    unfold inter at *
    cases x <;> simp [List.zipWith]

end Fp
