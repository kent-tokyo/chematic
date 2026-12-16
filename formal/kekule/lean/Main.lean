import Kekule.Search
import Kekule.RoundTrip
/-!
# Differential checker

Reads cases exported by the Rust harness (`formal/kekule/harness`) on stdin and
judges every Rust `kekulize` result against the Lean specification:

* `checkKekule` is proved equal to the specification (`checkKekule_iff`);
* `search` is proved to find an assignment iff one exists (`search_none_iff`).

Input, one block per case:

    c <id>
    e a0 b0 a1 b1 ...      aromatic bonds, in Rust bond order
    m i j k ...            must-match atoms
    x i ...                atoms a Rust heuristic may leave unmatched
    r ok k0 k1 ...         Rust Ok: indices (into the `e` list) of Double bonds
    r err                  Rust Err
-/
open Kekule

structure Case where
  id : String := ""
  edges : Array Edge := #[]
  must : List Nat := []
  excl : List Nat := []
  result : Option (List Nat) := none

def nums (ws : List String) : List Nat := ws.filterMap String.toNat?

def pairs : List Nat → List Edge
  | a :: b :: rest => (a, b) :: pairs rest
  | _ => []

inductive Verdict
  | pass | passRelaxed | passErr | heuristicDeviation
  | invalidOutput | completenessBug | badInput
  deriving BEq, Repr

def Verdict.isBug : Verdict → Bool
  | .invalidOutput | .completenessBug | .badInput => true
  | _ => false

def judge (c : Case) : Verdict := Id.run do
  let S := c.must
  if !(decide S.Nodup) then return .badInput
  let E := restrict c.edges.toList S
  let feasible := (search E S).isSome
  match c.result with
  | none => return if feasible then .completenessBug else .passErr
  | some idxs =>
    if idxs.any (· ≥ c.edges.size) then return .badInput
    let D := idxs.map (fun i => c.edges[i]!)
    if checkKekule E S D then return .pass
    let relaxed := S.filter (fun v => !c.excl.contains v)
    if checkKekule E relaxed D then
      return if feasible then .heuristicDeviation else .passRelaxed
    return .invalidOutput

def parseLine (c : Case) (line : String) : Case :=
  match line.trimAscii.toString.splitOn " " with
  | "c" :: id :: _ => { c with id := id }
  | "e" :: rest => { c with edges := (pairs (nums rest)).toArray }
  | "m" :: rest => { c with must := nums rest }
  | "x" :: rest => { c with excl := nums rest }
  | "r" :: "ok" :: rest => { c with result := some (nums rest) }
  | "r" :: "err" :: _ => { c with result := none }
  | _ => c

partial def loop (h : IO.FS.Stream) (cur : Case) (counts : Array Nat) : IO (Array Nat) := do
  let line ← h.getLine
  if line.isEmpty then return counts
  if line.trimAscii.toString == "end" then
    let v := judge cur
    let k := match v with
      | .pass => 0 | .passRelaxed => 1 | .passErr => 2 | .heuristicDeviation => 3
      | .invalidOutput => 4 | .completenessBug => 5 | .badInput => 6
    if v.isBug || v == .heuristicDeviation then
      IO.println s!"{repr v} {cur.id}"
    loop h {} (counts.modify k (· + 1))
  else
    loop h (parseLine cur line) counts

/-! ## roundtrip

One line per molecule:

    id | hB... | hA... | cB... | cA... | u v before arom after ...
    id | ERR                      (Rust kekulize failed after aromatize: a bug)
    id | ERR_INVALID_VALENCE      (the same, but the input already broke the
                                   valence rules: counted, not a failure)

where `hB`/`hA` are hydrogen counts and `cB`/`cA` charges per atom before
and after, and each bond gives its atoms, its order before, `1` if
aromaticity perception marked it aromatic, and its order after. The verdict
is `RoundTrip.checkRoundTrip` (proved sound by `roundTrip_sound`). -/

def parseRBonds : List Nat → Option (List RoundTrip.RBond)
  | [] => some []
  | u :: v :: b :: a :: c :: rest => do
    return { u, v, before := b, arom := a == 1, after := c } :: (← parseRBonds rest)
  | _ => none

def ints (ws : List String) : List Int := ws.filterMap String.toInt?

def words (s : String) : List String := (s.trimAscii.toString.splitOn " ").filter (· ≠ "")

open RoundTrip in
def judgeRoundTrip (line : String) : Except String (Option Nat) := do
  match line.splitOn "|" with
  | [id, err] =>
    if (words err) == ["ERR"] then throw s!"ROUNDTRIP_ERR {(words id).headD ""}"
    if (words err) == ["ERR_INVALID_VALENCE"] then return none
    throw s!"BAD_INPUT {line}"
  | [id, hB, hA, cB, cA, bonds] =>
    let id := (words id).headD ""
    let some bs := parseRBonds (nums (words bonds)) | throw s!"BAD_INPUT {id}"
    if checkRoundTrip bs (nums (words hB)) (nums (words hA)) (ints (words cB)) (ints (words cA)) then
      return some (bs.filter (·.arom)).length
    -- Say what failed.
    let bad := (atomsOf bs).eraseDups.filter fun v =>
      val RBond.before bs v != val RBond.after bs v || dbl RBond.before bs v > 1
    let changed := bs.filter (fun b => !bondOk b)
    throw s!"INVALID_ROUNDTRIP {id} atoms={bad} bonds={changed.map RBond.edge}"
  | _ => throw s!"BAD_INPUT {line}"

def runRoundTrip (h : IO.FS.Stream) : IO UInt32 := do
  let mut cases := 0
  let mut aromatic := 0
  let mut bugs := 0
  let mut invalid := 0
  repeat
    let line ← h.getLine
    if line.isEmpty then break
    if line.trimAscii.isEmpty then continue
    cases := cases + 1
    match judgeRoundTrip line with
    | .ok (some k) => aromatic := aromatic + k
    | .ok none => invalid := invalid + 1
    | .error e => IO.println e; bugs := bugs + 1
  IO.println s!"roundtrip_cases: {cases} aromatic_bonds: {aromatic} err_on_invalid_valence_input: {invalid}"
  IO.println s!"BUGS: {bugs}"
  return if cases == 0 || bugs > 0 then 1 else 0

def runKekule : IO UInt32 := do
  let counts ← loop (← IO.getStdin) {} #[0, 0, 0, 0, 0, 0, 0]
  let names := #["pass", "pass_relaxed", "pass_err", "heuristic_deviation",
    "INVALID_OUTPUT", "COMPLETENESS_BUG", "BAD_INPUT"]
  for i in [0:names.size] do
    IO.println s!"{names[i]!}: {counts[i]!}"
  return if counts[4]! + counts[5]! + counts[6]! > 0 then 1 else 0

def main (args : List String) : IO UInt32 := do
  match args with
  | [] => runKekule
  | ["roundtrip"] => runRoundTrip (← IO.getStdin)
  | _ => IO.eprintln "usage: kekule-check [roundtrip] < cases"; return 2
