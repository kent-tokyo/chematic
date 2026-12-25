import Fp.Exact
import Fp.Delta

/-!
# Frozen statements of the main fingerprint-search theorems

Each `def` restates one `main` theorem of `formal/catalog.json` as a `Prop`,
written here and not imported from the proof. `Challenges/Check.lean`
requires the proved theorem to have exactly this type, so weakening a theorem
in `Fp/` fails the build. See formal/README.md.
-/

namespace Challenges.Fp
open _root_.Fp

def population_sound : Prop :=
  ∀ (R : Rounding) {width q p i t : Nat},
    p ≤ width → i ≤ q → i ≤ p → Passes R t i q p →
    (populationBounds R width q t).1 ≤ p ∧ p ≤ (populationBounds R width q t).2

def minIntersection_sound : Prop :=
  ∀ (R : Rounding) {i q p t : Nat}, Passes R t i q p → minIntersection R q p t ≤ i

def fold_dist_le : Prop :=
  ∀ (w : Nat) (A B : List Bits), A.length = B.length →
    (∀ b ∈ A, b.length = w) → (∀ b ∈ B, b.length = w) →
    dist (fold w A) (fold w B) ≤ dist A.flatten B.flatten

def keep_iff : Prop :=
  ∀ (R : Rounding) {n w width t : Nat} (useFold : Bool) {QA B : List Bits},
    Uniform n w QA → Uniform n w B → n * w ≤ width →
    (keep R w width t useFold QA B = true ↔ t ≤ candScore R QA B)

def threshold_search_eq : Prop :=
  ∀ (R : Rounding) {n w width t : Nat} (useFold : Nat → Bool) (k : Nat)
    {QA : List Bits} {db order : List Entry},
    Uniform n w QA → n * w ≤ width → (∀ e ∈ db, Uniform n w e.2) →
    (db.map Prod.fst).Nodup → order.Perm db →
    topK k (prunedHits R w width t useFold QA order) = topK k (fullHits R t QA db)

def threshold_search_bounded_eq : Prop :=
  ∀ (R : Rounding) {n w width t : Nat} (useFold : Nat → Bool) (k : Nat)
    {QA : List Bits} {db order : List Entry},
    Uniform n w QA → n * w ≤ width → (∀ e ∈ db, Uniform n w e.2) →
    (db.map Prod.fst).Nodup → order.Perm db →
    rank (bounded k (prunedHits R w width t useFold QA order)) = topK k (fullHits R t QA db)

def exact_path_eq : Prop :=
  ∀ (R : Rounding) {n w : Nat} (useFold : Bool) (k : Nat) {QA : List Bits} {db : List Entry},
    Uniform n w QA → n * w ≤ 2048 → (∀ e ∈ db, Uniform n w e.2) →
    (db.map Prod.fst).Pairwise (· < ·) →
    exactPath R w k useFold QA (db.filter fun e => pop e.2.flatten == pop QA.flatten) =
      topK k (fullHits R (R.key 1 1) QA db)

def apply_diff : Prop :=
  ∀ {α : Type} [DecidableEq α] {base target : Delta.Index α} {d : Delta.Delta α},
    Delta.WF base → Delta.WF target → Delta.diff base target = some d →
    Delta.apply base d = some target

def apply_wf : Prop :=
  ∀ {α : Type} {base t : Delta.Index α} {d : Delta.Delta α},
    Delta.WF base → Delta.apply base d = some t → Delta.WF t

def apply_extends : Prop :=
  ∀ {α : Type} {base t : Delta.Index α} {d : Delta.Delta α},
    Delta.apply base d = some t → Delta.Extends base t

def diff_isSome_iff : Prop :=
  ∀ {α : Type} [DecidableEq α] {base target : Delta.Index α},
    Delta.WF base → Delta.WF target →
    ((Delta.diff base target).isSome = true ↔ Delta.Extends base target)

end Challenges.Fp
