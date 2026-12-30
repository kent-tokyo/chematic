import Graph.Edit
import Graph.Embed
import Graph.Maximum
import Graph.Threshold
import Graph.Reach
import Graph.Screen
import Graph.BondScreen
import Graph.AtomScreen
import Graph.Prune
import Graph.BondMatch
import Graph.Ring
import Graph.CycleSpace
import Graph.Canon
import Graph.CanonStereo
import Graph.CanonEZ
import Graph.Orbit

/-!
# Frozen statements of the main graph theorems

Each `def` below restates one `main` theorem of `formal/catalog.json` as a
`Prop`, written here and not imported from the proof. `Challenges/Check.lean`
then requires the proved theorem to have exactly this type. Weakening a
theorem in `Graph/` (for example `↔` to `→`, or an extra hypothesis) makes
`Challenges.Check` fail to build; changing a statement here is a visible,
reviewable edit of this file. Idea from openai/math `ComparatorChallenges`.
-/

namespace Challenges.Graph

section Edit
open _root_.Graph

def removeAtom_dir_follows_bond : Prop :=
  ∀ (k : Nat) (M : Mol) {b' : Nat} {d : String},
    (b', d) ∈ (removeAtom k M).dirs →
      ∃ b x, (b, d) ∈ M.dirs ∧ M.bonds[b]? = some x ∧
        (removeAtom k M).bonds[b']? = some (relabel (dropRemap k) x)

def renumber_id : Prop :=
  ∀ (M : Mol), WellFormed M →
    renumber (List.range M.atoms.length) (List.range M.atoms.length) M = M

def checkEmbedding_iff : Prop :=
  ∀ (Q : Query) (G : LGraph) (f : List Nat),
    checkEmbedding Q G f = true ↔ IsEmbedding Q G f

def embedding_iso : Prop :=
  ∀ {Q : Query} {G : LGraph} {f : List Nat},
    IsEmbedding Q G f → QSimple Q →
    Q.atoms.length = G.atoms.length → Q.bonds.length = G.bonds.length →
    (∀ x, x < G.atoms.length → x ∈ f) ∧ (∀ e ∈ G.bonds, key e.1 e.2.1 ∈ imageKeys Q f)

end Edit

section Maximum
open _root_.Graph _root_.Graph.Maximum

def best_ge_subgraph : Prop :=
  ∀ (left right : LGraph) (f : List (Option Nat)) (edges : List Edge),
    f.length = left.atoms.length →
    (∀ x ∈ f, x ∈ choices right) →
    (f.filterMap id).Nodup →
    labelsAgree left right f = true →
    edges.Sublist (commonEdges left right f) →
    Connected (selected f) edges →
    score left (selected f).length edges.length ≤ bestScore left right

def optimum_attained : Prop :=
  ∀ (left right : LGraph),
    (∃ f ∈ candidates left right,
      optimum left right = ((selected f).length, (commonEdges left right f).length)) ∨
      optimum left right = (0, 0)

def bond_best_ge_subgraph : Prop :=
  ∀ (left right : LGraph) (f : List (Option Nat)) (edges : List Edge),
    f.length = left.atoms.length →
    (∀ x ∈ f, x ∈ choices right) →
    (f.filterMap id).Nodup →
    labelsAgree left right f = true →
    edges.Sublist (commonEdges left right f) →
    Connected (selected f) edges →
    bondScore left (selected f).length edges.length ≤ bestBondScore left right

def bond_optimum_attained : Prop :=
  ∀ (left right : LGraph),
    (∃ f ∈ candidates left right,
      bondOptimum left right = ((commonEdges left right f).length, (selected f).length)) ∨
      bondOptimum left right = (0, 0)

end Maximum

section Threshold
open _root_.Graph.Threshold

def threshold_pair_maximum : Prop :=
  ∀ (pairAB pairAC pairBC : Nat → Prop) (ab ac bc : Nat),
    pairAB ab → pairAC ac → pairBC bc →
    (∀ x, pairAB x → x ≤ ab) → (∀ x, pairAC x → x ≤ ac) → (∀ x, pairBC x → x ≤ bc) →
    (pairAB (bestOfThree ab ac bc) ∨
      pairAC (bestOfThree ab ac bc) ∨ pairBC (bestOfThree ab ac bc)) ∧
    ∀ x, (pairAB x ∨ pairAC x ∨ pairBC x) → x ≤ bestOfThree ab ac bc

end Threshold

section Reach
open _root_.Graph.Reach

def certified_completion_bound : Prop :=
  ∀ (labels targets : List Nat) (mapped excluded : List Nat)
    (edges allowed : List (Nat × Nat)) (candidate extension : List Nat)
    (image : Nat → Nat),
    closureCertificate labels.length mapped excluded edges allowed
      (closure labels.length mapped excluded edges allowed) = true →
    Growth (finiteState labels.length mapped excluded edges allowed) extension →
    (∀ i ∈ candidate, i ∈ mapped ∨ i ∈ extension) →
    (∀ i ∈ candidate, i < labels.length) →
    candidate.Nodup →
    (∀ x ∈ candidate, ∀ y ∈ candidate, image x = image y → x = y) →
    (∀ i ∈ candidate, image i < targets.length ∧ labels[i]? = targets[image i]?) →
    (∀ i ∈ candidate, ∃ z < 256, labels[i]? = some z) →
    candidate.length ≤ referenceBound labels targets mapped excluded edges allowed

end Reach

section Screen
open _root_.Graph.Screen

def implied_sound : Prop :=
  ∀ (atom : Atom) (q : Query) (z : Nat),
    implied q = some z → accepts atom q = true → atom.atomicNumber = z

def passes_of_fits : Prop :=
  ∀ {qs : List Query} {atoms : List Atom}, qs ≠ [] → Fits qs atoms → passes qs atoms = true

end Screen

section BondScreen
open _root_.Graph.BondScreen

def required_present : Prop :=
  ∀ {Q : QGraph} {T : TGraph} {f : Nat → Nat},
    IsEmbedding Q T f → Simple Q → ∀ k ∈ required Q, k ∈ present T

end BondScreen

section AtomScreen
open _root_.Graph.AtomScreen

def atom_required_present : Prop :=
  ∀ {feats : List Nat} {labels : List Label} {props : List Nat},
    (∀ q ∈ labels, ∃ p ∈ props, p &&& q.1 = q.2 &&& q.1) →
    ∀ k ∈ required feats labels, k ∈ offered feats props

end AtomScreen

section Prune
open _root_.Graph.Reach

/-- The exclude states are written out here, not taken from `Graph.Prune`. -/
def branch_cover : Prop :=
  ∀ (s : State) (f : Nat) {vertices : List Nat}, Growth s vertices →
    (f ∈ vertices ∧ ∃ u, s.mapped u ∧ s.adjacent u f ∧ s.allowed u f) ∨
    (Growth { s with allowed := fun u v => s.allowed u v ∧ ¬ (s.mapped u ∧ v = f) } vertices ∧
      ((∀ w, s.adjacent w f → ¬ s.mapped w → s.excluded w) →
        Growth { s with allowed := fun u v => s.allowed u v ∧ ¬ (s.mapped u ∧ v = f),
                        excluded := fun v => s.excluded v ∨ v = f } vertices))

end Prune

section BondMatch
open _root_.Graph.BondMatch

def matchRef_iff : Prop :=
  ∀ (Q : QGraph) (T : TGraph), matchRef Q T = true ↔ HasMatch Q T

end BondMatch

section Ring
open _root_.Graph.Ring

def onCycle_iff : Prop :=
  ∀ (n : Nat) (bonds : List (Nat × Nat)) (v : Nat), onCycle n bonds v = true ↔ OnCycle n bonds v

end Ring

section CycleSpace
open _root_.Graph.CycleSpace

def checkBasis_sound : Prop :=
  ∀ {bonds : List (Nat × Nat)} {rings : List (List Nat)} {order ends K : List Nat} {B : List V},
    checkBasis bonds rings order ends K B = true →
      (∀ r ∈ rings, IsRing bonds r) ∧
      (∀ x ∈ rings.map (ringVec bonds), InSpace bonds x) ∧
      Independent (rings.map (ringVec bonds)) ∧
      ∀ x, InSpace bonds x → ∃ s : Nat → Bool, comb s (rings.map (ringVec bonds)) = x

end CycleSpace

section Canon
open _root_.Graph.Canon

def sameCanon_iso : Prop :=
  ∀ {G H P : LGraph} {f g : Nat → Nat},
    checkIso G P f = true → checkIso P H g = true → IsIso G H (g ∘ f)

end Canon

section CanonStereo
open _root_.Graph.Canon _root_.Graph.CanonStereo

def sameCanonStereo_iso : Prop :=
  ∀ {G H P : LGraph} {cG cH cP : List Center} {f g : Nat → Nat},
    checkIso G P f = true → checkIso P H g = true →
    checkStereo cG cP f P.atoms.length = true → checkStereo cP cH g H.atoms.length = true →
    IsIso G H (g ∘ f) ∧ StereoIso cG cH (g ∘ f)

end CanonStereo

section CanonEZ
open _root_.Graph.Canon _root_.Graph.CanonEZ

def sameCanonEZ_iso : Prop :=
  ∀ {G H P : LGraph} {fG fH fP : List Fact} {f g : Nat → Nat},
    checkIso G P f = true → checkIso P H g = true →
    checkEZ G P fG fP f = true → checkEZ P H fP fH g = true →
    IsIso G H (g ∘ f) ∧ EZIso G H fG fH (g ∘ f)

def sameCanonEZ_both : Prop :=
  ∀ {G H P : LGraph} {fG fH fP : List Fact} {f g f' g' : Nat → Nat},
    checkIso G P f = true → checkIso P H g = true →
    checkIso H P f' = true → checkIso P G g' = true →
    checkEZ G P fG fP f = true → checkEZ P H fP fH g = true →
    checkEZ H P fH fP f' = true → checkEZ P G fP fG g' = true →
    (IsIso G H (g ∘ f) ∧ EZIso G H fG fH (g ∘ f)) ∧
      (IsIso H G (g' ∘ f') ∧ EZIso H G fH fG (g' ∘ f'))

end CanonEZ

section Orbit
open _root_.Graph.Orbit

def pruned_min : Prop :=
  ∀ {S V : Type} {kids : S → List S} {val : S → V} {reps : S → List S}, Cover kids val reps →
    ∀ (le : V → V → Prop) (n : Nat) (s : S) (m : V),
    IsMin le (leaves reps val n s) m ↔ IsMin le (leaves kids val n s) m

end Orbit

end Challenges.Graph
