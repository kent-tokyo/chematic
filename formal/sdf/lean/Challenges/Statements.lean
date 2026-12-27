import Sdf.Split

/-!
# Frozen statements of the main SDF splitting theorems

Each `def` restates one `main` theorem of `formal/catalog.json` as a `Prop`,
written here and not imported from the proof. `Challenges/Check.lean`
requires the proved theorem to have exactly this type, so weakening a theorem
in `Sdf/` fails the build. See formal/README.md.
-/

namespace Challenges.Sdf
open _root_.Sdf

def records_flatten : Prop :=
  ∀ {α : Type} (isTerm isBlank : α → Bool),
    (∀ x, isTerm x = true → isBlank x = false) → ∀ (lines : List α),
    (records isTerm isBlank lines = [] ∧ lines.all isBlank = true) ∨
      (records isTerm isBlank lines).flatten = lines

def resume_eq : Prop :=
  ∀ {α : Type} (isTerm isBlank : α → Bool),
    (∀ x, isTerm x = true → isBlank x = false) → ∀ (lines : List α) (k : Nat),
    records isTerm isBlank
        (lines.drop ((records isTerm isBlank lines).take k).flatten.length) =
      (records isTerm isBlank lines).drop k

def reader_eq_records : Prop :=
  ∀ {α : Type} (isTerm isBlank : α → Bool),
    (∀ x, isTerm x = true → isBlank x = false) → ∀ (lines : List α),
    reader isTerm isBlank lines =
      ((records isTerm isBlank lines).map (body isTerm)).filter (fun b => !b.all isBlank)

end Challenges.Sdf
