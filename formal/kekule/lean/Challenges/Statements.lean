import Kekule.Spec
import Kekule.Search
import Kekule.RoundTrip

/-!
# Frozen statements of the main Kekulé theorems

Each `def` restates one `main` theorem of `formal/catalog.json` as a `Prop`,
written here and not imported from the proof. `Challenges/Check.lean`
requires the proved theorem to have exactly this type, so weakening a theorem
in `Kekule/` fails the build. Idea from openai/math `ComparatorChallenges`.
-/

namespace Challenges.Kekule
open _root_.Kekule

def checkKekule_iff : Prop :=
  ∀ (E : List Edge) (S : List Nat) (D : List Edge), checkKekule E S D = true ↔ IsKekule E S D

def search_none_iff : Prop :=
  ∀ (edges : List Edge) (S : List Nat), S.Nodup →
    (search (restrict edges S) S = none ↔ ¬ ∃ D, IsKekule (restrict edges S) S D)

section RoundTrip
open _root_.Kekule.RoundTrip

def roundTrip_sound : Prop :=
  ∀ {bs : List RBond} {hB hA : List Nat} {cB cA : List Int},
    checkRoundTrip bs hB hA cB cA = true →
      (∀ b ∈ bs, b.arom = false → b.after = b.before) ∧
      hA = hB ∧ cA = cB ∧
      (∀ v, val RBond.after bs v = val RBond.before bs v) ∧
      (∀ S : List Nat, (∀ v ∈ S, 1 ≤ dbl RBond.before bs v) →
        IsKekule (aromEdges bs) S (doubles bs)) ∧
      (∀ e ∈ doubles bs, ∀ v, touches e v = true → 1 ≤ dbl RBond.before bs v)

end RoundTrip

end Challenges.Kekule
