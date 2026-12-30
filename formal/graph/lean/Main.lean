import Std.Data.HashMap
import Graph.Edit
import Graph.Embed
import Graph.Reach
import Graph.Maximum
import Graph.Threshold
import Graph.Screen
import Graph.BondScreen
import Graph.AtomScreen
import Graph.BondMatch
import Graph.Ring
import Graph.CycleSpace
import Graph.Canon
import Graph.CanonStereo
import Graph.CanonEZ
import Graph.Orbit
/-!
# Differential checker

`graph-check edit`, `graph-check mcs`, `graph-check screen`, `graph-check screen-bonds`, `graph-check smarts-match` and `graph-check ring-atoms` read cases exported by the Rust
harness (`formal/graph/harness`) on stdin.

## `edit`

Each case is a molecule followed by edit steps. Every step carries the Rust
result, and the checker compares it with the reference `removeAtom` /
`removeBond` / `renumber` applied to the **previous Rust state**, so each Rust
edit is judged on its own.

    c <id>
    mol ... endmol                 initial state
    op ra|wa <atom>                Molecule::remove_atom / with_atom_removed
    rm <new index or -1> ...       remap table Rust returned
    op rb|wb <bond>                Molecule::remove_bond / with_bond_removed
    op rn <perm...> / <inv...>     Molecule::renumber_atoms(perm)
    mol ... endmol                 Rust state after the step
    end

    mol block:  a <payload> | b <u> <v> <payload> | j <atom> <nb> <bond> ...
                d <bond> <dir> | k <bond> <atom> | u <bond> | f <atom> <x> ...
                g <kind> <n> <atoms...> <bonds...>

## `mcs`

    c <id>
    exact                        compute optimum for default-options runs (≤6 atoms);
                                 runs named bonds-* use the bond-first optimum
    g <name>; ga <labels...>; gb <u> <v> <class> ...   input graphs
    cert <from> <to> <f...>        a planted embedding of graph `from` into `to`
    run <name> <first> <second> exh|lim
    q <n> <allowed...>; qb <u> <v> <classes> ...       Rust MCS query
    e1 <f...> | e1 none; e2 ...                        Rust matcher embeddings
    s ok|err; sq..., sqb..., s1..., s2...              SMARTS round trip
    endrun
    same <run> <run>               metamorphic pair: equal sizes expected
    end

## `screen`

    <id> <exists> <finds> <required mask> <presence mask> <z aromatic>... / <queries...>

Queries are in prefix notation. A number denotes an atomic number, and
`arom`, `aliph`, `any`, `and`, `or`, and `not` denote the other constructors.

## `smarts-match`

    <id> <plain> <perceived> <prepared> | <z aromatic>... | <u v order>... | <z aromatic>... | <u v order>... | <queries...> | <u v s|d|a|u>...

The answers of `has_match_with_config`, `has_match_perceived` and
`PreparedQuery::has_match_perceived` (no visit budget), the target as given,
the perceived target the last two search (orders: 1 single, 2 double,
3 triple, 4 aromatic), and the query (bonds single, double, any,
unspecified). Lean's `matchRef` judges the plain answer on the first target
and the other two on the perceived one; false positives and false negatives
are counted separately.

## `ring-atoms`

    <id> <atoms> <prepared [R]> <prepared [!R]> | <u v>... | <atoms matching [R]> | <atoms matching [!R]>

Every atom must match exactly one of `[R]` and `[!R]`, as `Ring.onCycle`
says; `PreparedQuery` must find a match exactly when some atom does.

## `screen-bonds`

    <id> <prepared> <perceived> | <z aromatic>... | <u v>... | <queries...> | <u v>... | <query bits> | <target bits> | <embedding>

Target atoms and bonds, query atoms (prefix notation as above) and bonds,
the bond / two-bond-path bits Rust built for the query and the target
(`query_bond_path_signature`, `target_bond_path_signature`; bond bits 0..511,
path bits 512..1023), and the first embedding the plain matcher found (empty
if none). `<prepared>` is `PreparedQuery::has_match_perceived` and
`<perceived>` the unprepared `has_match_perceived`, which uses no bit screen:
they must agree.
-/
open Graph

def nums (ws : List String) : List Nat := ws.filterMap String.toNat?

def words (line : String) : List String :=
  (line.trimAscii.toString.splitOn " ").filter (· ≠ "")

def sortKey {β} (l : List (Nat × β)) : List (Nat × β) := l.mergeSort (fun a b => a.1 ≤ b.1)

def normalize (M : Mol) : Mol :=
  { M with dirs := sortKey M.dirs, anchors := sortKey M.anchors,
           unspec := M.unspec.mergeSort, frames := sortKey M.frames }

def emptyMol : Mol := ⟨[], [], [], [], [], [], [], []⟩

def parseMolLine (M : Mol) (ws : List String) : Mol :=
  match ws with
  | ["a", p] => { M with atoms := M.atoms ++ [p] }
  | ["b", u, v, p] => { M with bonds := M.bonds ++ [⟨u.toNat!, v.toNat!, p⟩] }
  | "j" :: _ :: rest =>
    let rec pairs : List Nat → List (Nat × Nat)
      | a :: b :: r => (a, b) :: pairs r
      | _ => []
    { M with adj := M.adj ++ [pairs (nums rest)] }
  | ["d", b, d] => { M with dirs := M.dirs ++ [(b.toNat!, d)] }
  | ["k", b, a] => { M with anchors := M.anchors ++ [(b.toNat!, a.toNat!)] }
  | ["u", b] => { M with unspec := M.unspec ++ [b.toNat!] }
  | "f" :: c :: rest => { M with frames := M.frames ++ [(c.toNat!, nums rest)] }
  | "g" :: kind :: n :: rest =>
    let xs := nums rest
    { M with groups := M.groups ++ [⟨kind, xs.take n.toNat!, xs.drop n.toNat!⟩] }
  | _ => M

/-! ## edit -/

inductive Op
  | removeAtom (k : Nat) (remap : List Int)
  | removeBond (b : Nat)
  | renumber (perm inv : List Nat)

structure EditState where
  id : String := ""
  prev : Option Mol := none
  op : Option Op := none
  opName : String := ""
  cur : Mol := emptyMol
  inMol : Bool := false
  counts : Array Nat := #[0, 0, 0]   -- steps passed, MISMATCH, BAD_INPUT

def isPermB (n : Nat) (perm inv : List Nat) : Bool :=
  perm.length == n && inv.length == n &&
  (List.range n).all fun i => match inv[i]? with
    | some j => perm[j]? == some i
    | none => false

def diffFields (a b : Mol) : List String :=
  let a := normalize a
  let b := normalize b
  [("atoms", a.atoms == b.atoms), ("bonds", a.bonds == b.bonds), ("adjacency", a.adj == b.adj),
   ("bond_directions", a.dirs == b.dirs), ("direction_anchors", a.anchors == b.anchors),
   ("unspecified_bond_stereo", a.unspec == b.unspec),
   ("stereo_neighbor_order", a.frames == b.frames), ("stereo_groups", a.groups == b.groups)]
  |>.filterMap fun (n, ok) => if ok then none else some n

/-- Judge one step: `none` = pass, `some msg` = verdict. -/
def judgeStep (prev : Mol) (op : Op) (rust : Mol) : Option String :=
  let n := prev.atoms.length
  match op with
  | .removeAtom k remap =>
    if k ≥ n then some "BAD_INPUT atom index" else
    let expectRemap : List Int := (List.range n).map fun i =>
      match dropRemap k i with | some j => (j : Int) | none => -1
    if remap != expectRemap then some "MISMATCH remap" else
    match diffFields (removeAtom k prev) rust with
    | [] => none
    | fs => some s!"MISMATCH {fs}"
  | .removeBond b =>
    if b ≥ prev.bonds.length then some "BAD_INPUT bond index" else
    match diffFields (removeBond b prev) rust with
    | [] => none
    | fs => some s!"MISMATCH {fs}"
  | .renumber perm inv =>
    if !isPermB n perm inv then some "BAD_INPUT permutation" else
    match diffFields (renumber perm inv prev) rust with
    | [] => none
    | fs => some s!"MISMATCH {fs}"

def parseInts (ws : List String) : List Int := ws.filterMap String.toInt?

def editLine (s : EditState) (ws : List String) : IO EditState := do
  match ws with
  | ["c", id] => return { s with id := id, prev := none, op := none }
  | ["mol"] => return { s with inMol := true, cur := emptyMol }
  | ["endmol"] =>
    let s := { s with inMol := false }
    match s.prev, s.op with
    | some prev, some op =>
      match judgeStep prev op s.cur with
      | none => return { s with prev := some s.cur, op := none, counts := s.counts.modify 0 (· + 1) }
      | some msg =>
        IO.println s!"{msg} {s.id} step={s.opName}"
        let k := if msg.startsWith "BAD_INPUT" then 2 else 1
        return { s with prev := some s.cur, op := none, counts := s.counts.modify k (· + 1) }
    | _, _ => return { s with prev := some s.cur }
  | "op" :: "ra" :: k :: _ | "op" :: "wa" :: k :: _ =>
    return { s with op := some (.removeAtom k.toNat! []), opName := String.intercalate "_" ws }
  | "rm" :: rest =>
    match s.op with
    | some (.removeAtom k _) => return { s with op := some (.removeAtom k (parseInts rest)) }
    | _ => return s
  | "op" :: "rb" :: b :: _ | "op" :: "wb" :: b :: _ =>
    return { s with op := some (.removeBond b.toNat!), opName := String.intercalate "_" ws }
  | "op" :: "rn" :: rest =>
    let perm := nums (rest.takeWhile (· ≠ "/"))
    let inv := nums ((rest.dropWhile (· ≠ "/")).drop 1)
    return { s with op := some (.renumber perm inv), opName := "renumber" }
  | _ => if s.inMol then return { s with cur := parseMolLine s.cur ws } else return s

/-! ## mcs -/

structure Run where
  name : String := ""
  first : String := ""
  second : String := ""
  exhaustive : Bool := false
  q : Option Query := some ⟨[], []⟩
  e1 : Option (List Nat) := none
  e2 : Option (List Nat) := none
  e3 : Option (List Nat) := none
  smarts : Bool := false
  sq : Option Query := some ⟨[], []⟩
  s1 : Option (List Nat) := none
  s2 : Option (List Nat) := none

structure McsCase where
  id : String := ""
  exact : Bool := false
  graphs : List (String × LGraph) := []
  certs : List (String × String × List Nat) := []
  runs : List Run := []
  same : List (String × String) := []
  cur : Option Run := none

def parseAllowed (t : String) : Option (List Nat) :=
  if t == "-" then none else some (nums (t.splitOn ","))

def triples : List String → List (Nat × Nat × String)
  | u :: v :: c :: r => (u.toNat!, v.toNat!, c) :: triples r
  | _ => []

def parseQueryAtoms (ws : List String) : Option Query :=
  (ws.mapM parseAllowed).map fun atoms => ⟨atoms, []⟩

def parseQueryBonds (q : Option Query) (ws : List String) : Option Query := do
  let q ← q
  let bonds ← (triples ws).mapM fun (u, v, c) => (parseAllowed c).map (u, v, ·)
  return { q with bonds }

def parseEmb (ws : List String) : Option (List Nat) :=
  if ws == ["none"] then none else some (nums ws)

def modifyLast {α} (l : List α) (f : α → α) : List α :=
  match l.reverse with
  | x :: r => (f x :: r).reverse
  | [] => []

def mcsLine (c : McsCase) (ws : List String) : McsCase :=
  let upd (f : Run → Run) := { c with cur := c.cur.map f }
  match ws with
  | ["c", id] => { c with id := id }
  | ["exact"] => { c with exact := true }
  | ["g", name] => { c with graphs := c.graphs ++ [(name, ⟨[], []⟩)] }
  | "ga" :: rest =>
    { c with graphs := modifyLast c.graphs fun (n, g) => (n, { g with atoms := nums rest }) }
  | "gb" :: rest =>
    { c with graphs := modifyLast c.graphs fun (n, g) =>
        (n, { g with bonds := (triples rest).map fun (u, v, k) => (u, v, k.toNat!) }) }
  | "cert" :: a :: b :: rest => { c with certs := c.certs ++ [(a, b, nums rest)] }
  | ["run", name, a, b, st] =>
    { c with cur := some { name := name, first := a, second := b, exhaustive := st == "exh" } }
  | "q" :: _ :: rest => upd fun r => { r with q := parseQueryAtoms rest }
  | "qb" :: rest => upd fun r => { r with q := parseQueryBonds r.q rest }
  | "e1" :: rest => upd fun r => { r with e1 := parseEmb rest }
  | "e2" :: rest => upd fun r => { r with e2 := parseEmb rest }
  | "e3" :: rest => upd fun r => { r with e3 := parseEmb rest }
  | ["s", st] => upd fun r => { r with smarts := st == "ok" }
  | "sq" :: _ :: rest => upd fun r => { r with sq := parseQueryAtoms rest }
  | "sqb" :: rest => upd fun r => { r with sq := parseQueryBonds r.sq rest }
  | "s1" :: rest => upd fun r => { r with s1 := parseEmb rest }
  | "s2" :: rest => upd fun r => { r with s2 := parseEmb rest }
  | ["endrun"] => match c.cur with
    | some r => { c with runs := c.runs ++ [r], cur := none }
    | none => c
  | ["same", a, b] => { c with same := c.same ++ [(a, b)] }
  | _ => c

/-- A graph as the query that matches exactly its own labels. -/
def Query.ofGraph (G : LGraph) : Query :=
  ⟨G.atoms.map ([·]), G.bonds.map fun (u, v, k) => (u, v, [k])⟩

def qsimpleB (Q : Query) : Bool :=
  Q.bonds.all (fun q => q.1 != q.2.1) && (Q.bonds.map fun q => key q.1 q.2.1).Nodup

def connectedB (G : LGraph) : Bool := Id.run do
  let n := G.atoms.length
  if n == 0 then return true
  let mut seen := (List.range n).map (· == 0)
  for _ in [0:n] do
    for (u, v, _) in G.bonds do
      if seen[u]?.getD false || seen[v]?.getD false then
        seen := (seen.set u true).set v true
  return seen.all id

/-- Runs with the bond-first objective (`McsObjective::BondCount`). -/
def bondFirst (r : Run) : Bool := r.name.startsWith "bonds-"

/-- Verdicts of one MCS case (bugs are upper case). Also returns the number of
runs whose result was proved isomorphic to a planted graph and the number
of exact comparisons. -/
def judgeMcs (c : McsCase) : List String × Nat × Nat := Id.run do
  let graph := fun n => (c.graphs.lookup n)
  let mut out : List String := []
  -- Certificates: identity for every graph plus the planted ones.
  let ids := c.graphs.map fun (n, g) => (n, n, List.range g.atoms.length)
  let mut lower : List (String × String × Nat × Nat) := []
  for (a, b, f) in ids ++ c.certs do
    match graph a, graph b with
    | some ga, some gb =>
      if !checkEmbedding (Query.ofGraph ga) gb f || !connectedB ga ||
          !qsimpleB (Query.ofGraph ga) then
        out := out ++ [s!"BAD_INPUT certificate {a}->{b}"]
      else lower := lower ++ [(a, b, ga.atoms.length, ga.bonds.length)]
    | _, _ => out := out ++ [s!"BAD_INPUT certificate {a}->{b}"]
  -- A verified, connected MCS result of one run is also a planted common
  -- subgraph for every other run on the same pair of inputs, in either order.
  let mut witnessed : List (String × String × Nat × Nat × String) := []
  for r in c.runs do
    match graph r.first, graph r.second, r.q, r.e1, r.e2 with
    | some g1, some g2, some q, some f1, some f2 =>
      let shape : LGraph := ⟨q.atoms.map fun _ => 0, q.bonds.map fun (u, v, _) => (u, v, 0)⟩
      if checkEmbedding q g1 f1 && checkEmbedding q g2 f2 && connectedB shape then
        witnessed := witnessed ++ [(r.first, r.second, q.atoms.length, q.bonds.length, r.name),
          (r.second, r.first, q.atoms.length, q.bonds.length, r.name)]
    | _, _, _, _, _ => pure ()
  let mut isos := 0
  let mut exactChecks := 0
  for r in c.runs do
    let (some g1, some g2) := (graph r.first, graph r.second)
      | out := out ++ [s!"BAD_INPUT run {r.name}"]
    let some q := r.q
      | out := out ++ [s!"{if c.exact then "UNSUPPORTED_QUERY" else "query_unsupported"} {r.name}"]
    if !qsimpleB q then out := out ++ [s!"NOT_SIMPLE {r.name}"]
    if c.exact then
      if g1.atoms.length > 6 || g2.atoms.length > 6 then
        out := out ++ [s!"BAD_INPUT exact size bound {r.name}"]
      else if q.atoms.length > min g1.atoms.length g2.atoms.length ||
          !q.atoms.all (·.length == 1) ||
          !q.bonds.all (fun (u, v, labels) =>
            u < q.atoms.length && v < q.atoms.length && labels.length == 1) then
        out := out ++ [s!"INVALID_DEFAULT_QUERY {r.name}"]
      else
        let vertices := List.range q.atoms.length
        let edges := q.bonds.map fun (u, v, _) => (u, v, 0)
        if !Maximum.connected vertices edges then
          out := out ++ [s!"DISCONNECTED {r.name}"]
        if r.exhaustive && bondFirst r then
          let (expectedBonds, expectedAtoms) := Maximum.bondOptimum g1 g2
          let (atoms, bonds) := (q.atoms.length, q.bonds.length)
          exactChecks := exactChecks + 1
          if (bonds, atoms) != (expectedBonds, expectedAtoms) then
            out := out ++ [s!"NON_OPTIMAL_BONDS {r.name} got {atoms}/{bonds}, expected {expectedAtoms}/{expectedBonds}"]
        else if r.exhaustive then
          let (expectedAtoms, expectedBonds) := Maximum.optimum g1 g2
          let (atoms, bonds) := (q.atoms.length, q.bonds.length)
          exactChecks := exactChecks + 1
          if (atoms, bonds) != (expectedAtoms, expectedBonds) then
            out := out ++ [s!"NON_OPTIMAL {r.name} got {atoms}/{bonds}, expected {expectedAtoms}/{expectedBonds}"]
    for (lbl, e, g) in [("first", r.e1, g1), ("second", r.e2, g2)] do
      match e with
      | none => if q.atoms.length > 0 then out := out ++ [s!"NO_EMBEDDING {r.name} {lbl}"]
      | some f => if !checkEmbedding q g f then out := out ++ [s!"INVALID_EMBEDDING {r.name} {lbl}"]
    if r.smarts then
      match r.sq with
      | none => out := out ++ [s!"smarts_query_unsupported {r.name}"]
      | some sq =>
        if sq.atoms.length != q.atoms.length || sq.bonds.length != q.bonds.length then
          out := out ++ [s!"SMARTS_MISMATCH {r.name}"]
        for (lbl, e, g) in [("first", r.s1, g1), ("second", r.s2, g2)] do
          match e with
          | none => if sq.atoms.length > 0 then out := out ++ [s!"SMARTS_NO_MATCH {r.name} {lbl}"]
          | some f =>
            if !checkEmbedding sq g f then out := out ++ [s!"SMARTS_INVALID_EMBEDDING {r.name} {lbl}"]
    else if q.atoms.length > 0 then out := out ++ [s!"smarts_err {r.name}"]
    -- Atoms-first only: a bond-first result may rightly have fewer atoms.
    if r.exhaustive && !bondFirst r then
      -- Best planted common subgraph of both inputs (lexicographic atoms, bonds).
      let cands := lower.filter (fun (_, b, _) => b == r.first) |>.filterMap fun (a, _, na, nb) =>
        if lower.any (fun (a', b', _) => a' == a && b' == r.second) then some (na, nb) else none
      let fromRuns := witnessed.filterMap fun (a, b, na, nb, w) =>
        if a == r.first && b == r.second then some (na, nb, w) else none
      let all : List (Nat × Nat × String) :=
        cands.map (fun (na, nb) => (na, nb, "planted")) ++ fromRuns
      let best : Nat × Nat × String := all.foldl
        (fun (acc : Nat × Nat × String) (cand : Nat × Nat × String) =>
          if cand.1 > acc.1 || (cand.1 == acc.1 && cand.2.1 > acc.2.1) then cand else acc)
        (0, 0, "")
      let (na, nb) := (q.atoms.length, q.bonds.length)
      if na < best.1 || (na == best.1 && nb < best.2.1) then
        out := out ++ [s!"UNDERSIZED {r.name} got {na}/{nb}, {best.2.2} has {best.1}/{best.2.1}"]
      else if (na == g2.atoms.length && nb == g2.bonds.length) &&
          (match r.e2 with | some f => checkEmbedding q g2 f | none => false) &&
          qsimpleB q then
        isos := isos + 1   -- `embedding_iso`: the MCS is the whole second input
  for (a, b) in c.same do
    match c.runs.find? (·.name == a), c.runs.find? (·.name == b) with
    | some ra, some rb =>
      if ra.exhaustive && rb.exhaustive then
        let size := fun (r : Run) => r.q.map fun q => (q.atoms.length, q.bonds.length)
        if size ra != size rb then out := out ++ [s!"NOT_INVARIANT {a} vs {b}"]
    | _, _ => out := out ++ [s!"BAD_INPUT same {a} {b}"]
  return (out, isos, exactChecks)

def isBug (v : String) : Bool := match v.toList.head? with
  | some ch => ch.isUpper
  | none => false

/-! ## threshold MCS -/

/-- Rank pairs lexicographically, with atoms as the primary objective. -/
def largerSize (x y : Nat × Nat) : Nat × Nat :=
  if x.1 > y.1 || (x.1 == y.1 && x.2 > y.2) then x else y

theorem largerSize_rank (a b c d : Nat) (hb : b < 16) (hd : d < 16) :
    let result := largerSize (a, b) (c, d)
    Threshold.rankSize result.1 result.2 =
      max (Threshold.rankSize a b) (Threshold.rankSize c d) := by
  simp only [largerSize, Threshold.rankSize]
  split
  · simp_all
    omega
  · simp_all
    omega

def judgeThreshold (c : McsCase) (baseline : List (String × String × Nat × Nat)) :
    List String × Nat × Nat := Id.run do
  let (some a, some b, some d) :=
    (c.graphs.lookup "A", c.graphs.lookup "B", c.graphs.lookup "C")
    | return (["BAD_INPUT graphs"], 0, 0)
  if [a, b, d].any (fun g => g.atoms.length > 6) then
    return (["BAD_INPUT size"], 0, 0)
  let expected := largerSize (Maximum.optimum a b)
    (largerSize (Maximum.optimum a d) (Maximum.optimum b d))
  let mut errors := []
  let mut exhaustive := 0
  let mut differences := 0
  if c.runs.map (·.name) != ["p0", "p1", "p2", "p3", "p4", "p5", "limited"] then
    errors := errors ++ ["BAD_INPUT expected six permutations and a limited run"]
  for run in c.runs do
    let some q := run.q
      | errors := errors ++ [s!"UNSUPPORTED_QUERY {run.name}"]
    if !qsimpleB q || !q.atoms.all (·.length == 1) ||
        !q.bonds.all (fun (u, v, classes) =>
          u < q.atoms.length && v < q.atoms.length && classes.length == 1) then
      errors := errors ++ [s!"INVALID_QUERY {run.name}"]
    let edges := q.bonds.map fun (u, v, _) => (u, v, 0)
    if !Maximum.connected (List.range q.atoms.length) edges then
      errors := errors ++ [s!"DISCONNECTED {run.name}"]
    if !q.atoms.isEmpty then
      let embeddings := [(run.e1, a), (run.e2, b), (run.e3, d)]
      let good := embeddings.filter fun (e, g) =>
        match e with
        | some f => checkEmbedding q g f
        | none => false
      if good.length < 2 then
        errors := errors ++ [s!"TOO_FEW_EMBEDDINGS {run.name}"]
    let actual := (q.atoms.length, q.bonds.length)
    if largerSize actual expected != expected then
      errors := errors ++ [s!"ABOVE_MAXIMUM {run.name} got {actual} maximum {expected}"]
    if run.exhaustive && run.name != "limited" then
      exhaustive := exhaustive + 1
      if actual != expected then
        differences := differences + 1
      match baseline.find? (fun (id, name, _, _) => id == c.id && name == run.name) with
      | some (_, _, atoms, bonds) =>
        if actual != (atoms, bonds) then
          errors := errors ++ [s!"BASELINE_MISMATCH {run.name} got {actual} expected ({atoms}, {bonds})"]
      | none => errors := errors ++ [s!"BAD_INPUT missing baseline {run.name}"]
  return (errors, exhaustive, differences)

def runThreshold (lines : Array String) : IO UInt32 := do
  let mut c : McsCase := {}
  let mut baseline : List (String × String × Nat × Nat) := []
  let mut cases := 0
  let mut checked := 0
  let mut differences := 0
  let mut limited := 0
  let mut bugs := 0
  for line in lines do
    let ws := words line
    match ws with
    | ["baseline", id, name, atoms, bonds] =>
      match atoms.toNat?, bonds.toNat? with
      | some a, some b => baseline := (id, name, a, b) :: baseline
      | _, _ => bugs := bugs + 1
    | ["end"] =>
      let (verdicts, count, nonoptimal) := judgeThreshold c baseline
      cases := cases + 1
      checked := checked + count
      limited := limited + (c.runs.filter fun r => r.name == "limited" && !r.exhaustive).length
      differences := differences + nonoptimal
      for verdict in verdicts do
        IO.println s!"{verdict} case={c.id}"
        bugs := bugs + 1
      c := {}
    | _ => c := mcsLine c ws
  IO.println s!"threshold_cases: {cases} exhaustive_runs: {checked}"
  IO.println s!"different_from_mathematical_maximum: {differences}"
  IO.println s!"limited_runs: {limited}"
  IO.println s!"BUGS: {bugs}"
  return if cases != 132 || checked != 792 || limited == 0 || baseline.length != 792 || bugs > 0 then 1 else 0

/-! ## screen -/

def parseScreenAtoms : List String → Option (List Screen.Atom)
  | [] => some []
  | z :: aromatic :: rest => do
    let number ← z.toNat?
    if aromatic != "0" && aromatic != "1" then none else
      return ⟨number, aromatic == "1"⟩ :: (← parseScreenAtoms rest)
  | _ => none

/-- Parse prefix queries from right to left using a stack of complete terms. -/
def parseScreenQueries (tokens : List String) : Option (List Screen.Query) :=
  tokens.foldrM (fun token stack =>
    match token, stack with
    | "and", l :: r :: rest => some (.and l r :: rest)
    | "or", l :: r :: rest => some (.or l r :: rest)
    | "not", q :: rest => some (.not q :: rest)
    | "arom", _ => some (.aromatic true :: stack)
    | "aliph", _ => some (.aromatic false :: stack)
    | "any", _ => some (.wildcard :: stack)
    | z, _ => z.toNat?.map fun n => .number n :: stack) []

def elementMask (numbers : List Nat) : Nat :=
  numbers.foldl (fun mask z => if 0 < z && z < 128 then mask ||| (1 <<< z) else mask) 0

def judgeScreen (ws : List String) : List String := Id.run do
  let id := ws.headD "unknown"
  let _ :: hasHit :: finds :: required :: presence :: rest := ws
    | return [s!"BAD_INPUT {id}"]
  let target := rest.takeWhile (· != "/")
  let "/" :: clauses := rest.drop target.length
    | return [s!"BAD_INPUT {id}"]
  let (some atoms, some queries) := (parseScreenAtoms target, parseScreenQueries clauses)
    | return [s!"BAD_INPUT {id}"]
  if queries.isEmpty then return [s!"BAD_INPUT empty query {id}"]
  let expected := if Screen.matchAtoms queries atoms then "1" else "0"
  let mut errors := []
  if hasHit != expected || finds != expected then
    errors := errors ++ [s!"SCREEN_MATCH {id} exists={hasHit} finds={finds} expected={expected}"]
  if required.toNat? != some (elementMask (queries.filterMap Screen.implied)) then
    errors := errors ++ [s!"REQUIRED_MASK {id}"]
  if presence.toNat? != some (elementMask (atoms.map (·.atomicNumber))) then
    errors := errors ++ [s!"PRESENCE_MASK {id}"]
  return errors

def runScreen (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  for line in lines do
    for verdict in judgeScreen (words line) do
      IO.println verdict
      bugs := bugs + 1
  IO.println s!"screen_cases: {lines.size}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 then 1 else 0

/-! ## screen-bonds -/

def parsePairs : List String → Option (List (Nat × Nat))
  | [] => some []
  | u :: v :: rest => do return (← u.toNat?, ← v.toNat?) :: (← parsePairs rest)
  | _ => none

def sameSet (a b : List Nat) : Bool := a.all (b.contains ·) && b.all (a.contains ·)

def judgeScreenBonds (line : String) : List String := Id.run do
  let fields := (line.splitOn "|").map fun f => words f
  let [[id, prepared, perceived], tAtoms, tBonds, qAtoms, qBonds, qBits, tBits, cert] := fields
    | return [s!"BAD_INPUT {line}"]
  let (some atoms, some bonds, some queries, some qbonds) :=
      (parseScreenAtoms tAtoms, parsePairs tBonds, parseScreenQueries qAtoms, parsePairs qBonds)
    | return [s!"BAD_INPUT {id}"]
  let Q : BondScreen.QGraph := ⟨queries, qbonds⟩
  let T : BondScreen.TGraph := ⟨atoms, bonds⟩
  let rustQ := nums qBits
  let rustT := nums tBits
  let mut errors := []
  if !sameSet rustQ (BondScreen.requiredBits Q) then
    errors := errors ++ [s!"QUERY_BITS {id} rust={rustQ} lean={(BondScreen.requiredBits Q).eraseDups}"]
  if !sameSet rustT (BondScreen.presentBits T) then
    errors := errors ++ [s!"TARGET_BITS {id} rust={rustT} lean={(BondScreen.presentBits T).eraseDups}"]
  let fs := nums cert
  let embeds := !cert.isEmpty && BondScreen.checkEmbedding Q T fs
  if !cert.isEmpty && !embeds then
    errors := errors ++ [s!"NO_EMBEDDING {id}"]
  if (id.startsWith "fixed-") && (id.endsWith "-none") == embeds then
    errors := errors ++ [s!"FIXTURE {id} embeds={embeds}"]
  if embeds && decide (BondScreen.Simple Q) then
    -- `bits_present`: these bits must be there; Rust dropping one is a bug.
    if !rustQ.all (rustT.contains ·) then
      errors := errors ++ [s!"SCREEN_DROPS_MATCH {id}"]
  if prepared != perceived then
    errors := errors ++ [s!"PREPARED_DIFFERS {id} prepared={prepared} unprepared={perceived}"]
  return errors

def runScreenBonds (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut embeds := 0
  let mut screened := 0
  for line in lines do
    let ws := (line.splitOn "|").map words
    if let [[_, _, _], _, _, _, _, qb, tb, cert] := ws then
      if !cert.isEmpty then embeds := embeds + 1
      else if !(nums qb).all ((nums tb).contains ·) then screened := screened + 1
    for verdict in judgeScreenBonds line do
      IO.println verdict
      bugs := bugs + 1
  IO.println s!"screen_bond_cases: {lines.size} embedding: {embeds} rejected_by_bits: {screened}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 then 1 else 0

/-! ## atom-screen

A `features <masks>` line, then one case per line:
`<id> <prepared> <perceived> | <mask value>* | <target props>* | <query bits> |
<target bits> | <query atom, target atom>* accepted | <match certificate>`.
-/

def judgeAtomScreen (line : String) : List String := Id.run do
  let fields := (line.splitOn "|").map words
  let [[id, prepared, perceived], qLabels, tProps, qBits, tBits, acc, cert] := fields
    | return [s!"BAD_INPUT {line}"]
  let (some labels, some props, some accepted) :=
      (parsePairs qLabels, some (nums tProps), parsePairs acc)
    | return [s!"BAD_INPUT {id}"]
  if props.length != tProps.length then return [s!"BAD_INPUT {id}"]
  let rustQ := nums qBits
  let rustT := nums tBits
  let mut errors := []
  if !sameSet rustQ (AtomScreen.requiredBits labels) then
    errors := errors ++ [s!"QUERY_BITS {id} rust={rustQ} lean={(AtomScreen.requiredBits labels).eraseDups}"]
  if !sameSet rustT (AtomScreen.offeredBits props) then
    errors := errors ++ [s!"TARGET_BITS {id} rust={rustT} lean={(AtomScreen.offeredBits props).eraseDups}"]
  -- The label must hold for every target atom the atom predicate accepts.
  for (i, t) in accepted do
    match labels[i]?, props[t]? with
    | some q, some p =>
      if !AtomScreen.consistent q p then
        errors := errors ++ [s!"LABEL_NOT_NECESSARY {id} query_atom={i} target_atom={t}"]
    | _, _ => errors := errors ++ [s!"BAD_INPUT {id} accepted {i} {t}"]
  let fs := nums cert
  let embeds := !cert.isEmpty
  if embeds then
    let ok := fs.length == labels.length && decide fs.Nodup &&
      (List.range labels.length).all fun i => accepted.contains (i, fs.getD i 0)
    if !ok then errors := errors ++ [s!"BAD_CERTIFICATE {id}"]
    -- `bits_present`: with every query atom consistent with its image, the
    -- required bits are offered; Rust dropping one is a bug.
    if !rustQ.all (rustT.contains ·) then
      errors := errors ++ [s!"SCREEN_DROPS_MATCH {id}"]
  if (id.startsWith "fixed-") && (id.endsWith "-none") == embeds then
    errors := errors ++ [s!"FIXTURE {id} embeds={embeds}"]
  if prepared != perceived then
    errors := errors ++ [s!"PREPARED_DIFFERS {id} prepared={prepared} unprepared={perceived}"]
  return errors

def runAtomScreen (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut cases := 0
  let mut embeds := 0
  let mut screened := 0
  let mut pairs := 0
  for line in lines do
    let ws := words line
    if ws.head? == some "features" then
      if nums ws.tail != AtomScreen.features then
        IO.println s!"FEATURES rust={nums ws.tail} lean={AtomScreen.features}"
        bugs := bugs + 1
      continue
    cases := cases + 1
    if let [_, _, _, qb, tb, acc, cert] := (line.splitOn "|").map words then
      pairs := pairs + acc.length / 2
      if !cert.isEmpty then embeds := embeds + 1
      else if !(nums qb).all ((nums tb).contains ·) then screened := screened + 1
    for verdict in judgeAtomScreen line do
      IO.println verdict
      bugs := bugs + 1
  IO.println s!"atom_screen_cases: {cases} embedding: {embeds} rejected_by_bits: {screened} accepted_pairs: {pairs}"
  IO.println s!"BUGS: {bugs}"
  return if cases == 0 || bugs > 0 then 1 else 0

/-! ## smarts-match -/

def parseOrders : List String → Option (List (Nat × Nat × Nat))
  | [] => some []
  | u :: v :: o :: rest => do return (← u.toNat?, ← v.toNat?, ← o.toNat?) :: (← parseOrders rest)
  | _ => none

def parseBondQs : List String → Option (List (Nat × Nat × BondMatch.BondQ))
  | [] => some []
  | u :: v :: b :: rest => do
    let q ← match b with
      | "s" => some BondMatch.BondQ.single
      | "d" => some .double
      | "a" => some .any
      | "u" => some .unspecified
      | _ => none
    return (← u.toNat?, ← v.toNat?, q) :: (← parseBondQs rest)
  | _ => none

/-- Per matcher: (false positives, false negatives). -/
abbrev Tally := Array (Nat × Nat)

def judgeSmartsMatch (line : String) (tally : Tally) : Except String (Tally × List String) := do
  let fields := (line.splitOn "|").map words
  let [[id, plain, perceived, prepared], rA, rB, pA, pB, qA, qB] := fields
    | throw s!"BAD_INPUT {line}"
  let (some ra, some rb, some pa, some pb, some qa, some qb) :=
      (parseScreenAtoms rA, parseOrders rB, parseScreenAtoms pA, parseOrders pB,
        parseScreenQueries qA, parseBondQs qB)
    | throw s!"BAD_INPUT {id}"
  if qa.length > 4 || ra.length > 6 || pa.length != ra.length then
    throw s!"BAD_INPUT out of range {id}"
  let Q : BondMatch.QGraph := ⟨qa, qb⟩
  let raw := BondMatch.matchRef Q ⟨ra, rb⟩
  let view := BondMatch.matchRef Q ⟨pa, pb⟩
  let mut tally := tally
  let mut errors := []
  for (k, name, got, want) in [(0, "plain", plain, raw), (1, "perceived", perceived, view),
      (2, "prepared", prepared, view)] do
    let (fp, fn) := tally[k]!
    if got == "1" && !want then
      tally := tally.set! k (fp + 1, fn)
      errors := errors ++ [s!"FALSE_POSITIVE {name} {id}"]
    else if got == "0" && want then
      tally := tally.set! k (fp, fn + 1)
      errors := errors ++ [s!"FALSE_NEGATIVE {name} {id}"]
    else if got != "0" && got != "1" then
      throw s!"BAD_INPUT {id}"
  return (tally, errors)

def runSmartsMatch (lines : Array String) : IO UInt32 := do
  let mut tally : Tally := #[(0, 0), (0, 0), (0, 0)]
  let mut bugs := 0
  let mut hits := 0
  for line in lines do
    match judgeSmartsMatch line tally with
    | .error e => IO.println e; bugs := bugs + 1
    | .ok (t, errors) =>
      tally := t
      for e in errors do IO.println e; bugs := bugs + 1
      if line.startsWith "fixed-" then IO.println s!"  {(line.splitOn "|").head!.trimAscii}"
      if ((line.splitOn "|").head!.splitOn " ").getD 1 "" == "1" then hits := hits + 1
  IO.println s!"smarts_match_cases: {lines.size} plain_matches: {hits}"
  for (k, name) in [(0, "plain"), (1, "perceived"), (2, "prepared")] do
    let (fp, fn) := tally[k]!
    IO.println s!"{name}: false_positive {fp} false_negative {fn}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 then 1 else 0

/-! ## ring-atoms -/

def judgeRingAtoms (line : String) : Except String (Nat × Nat × List String) := do
  let fields := (line.splitOn "|").map words
  let [[id, nStr, pR, pNotR], bondWs, ringWs, chainWs] := fields
    | throw s!"BAD_INPUT {line}"
  let (some n, some bonds) := (nStr.toNat?, parsePairs bondWs)
    | throw s!"BAD_INPUT {id}"
  let rust := nums ringWs
  let rustChain := nums chainWs
  let truth := (List.range n).filter (Ring.onCycle n bonds)
  let mut fp := 0
  let mut fn := 0
  let mut errors := []
  for v in List.range n do
    let ring := truth.contains v
    if rust.contains v && !ring then
      fp := fp + 1; errors := errors ++ [s!"FALSE_RING {id} atom={v}"]
    if !rust.contains v && ring then
      fn := fn + 1; errors := errors ++ [s!"MISSED_RING {id} atom={v}"]
    if rustChain.contains v == ring then
      errors := errors ++ [s!"NOT_R {id} atom={v} ring={ring}"]
  if (pR == "1") != !truth.isEmpty then
    errors := errors ++ [s!"PREPARED_R {id} rust={pR}"]
  if (pNotR == "1") != (truth.length < n) then
    errors := errors ++ [s!"PREPARED_NOT_R {id} rust={pNotR}"]
  return (fp, fn, errors)

def runRingAtoms (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut fp := 0
  let mut fn := 0
  let mut atoms := 0
  let mut ringAtoms := 0
  for line in lines do
    match judgeRingAtoms line with
    | .error e => IO.println e; bugs := bugs + 1
    | .ok (a, b, errors) =>
      fp := fp + a; fn := fn + b
      for e in errors do IO.println e; bugs := bugs + 1
    let ws := words line
    atoms := atoms + ((ws.getD 1 "0").toNat?.getD 0)
    ringAtoms := ringAtoms + (nums (((line.splitOn "|").getD 2 "").splitOn " ")).length
  IO.println s!"ring_cases: {lines.size} atoms: {atoms} rust_ring_atoms: {ringAtoms}"
  IO.println s!"[R] false_positive (chain atom accepted): {fp} false_negative (ring atom rejected): {fn}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 then 1 else 0

/-! ## cycle-basis

The certificate (spanning forest, peeling order, inverse matrix) is computed
here by ordinary code; only `CycleSpace.checkBasis` decides the verdict. -/

/-- Union-find root (no path compression; the graphs are small). -/
partial def ufRoot (parent : Array Nat) (v : Nat) : Nat :=
  let p := parent.getD v v
  if p == v then v else ufRoot parent p

/-- Split bond indices into a spanning forest and the rest (`K`). -/
def forestSplit (n : Nat) (bonds : List (Nat × Nat)) : List Nat × List Nat := Id.run do
  let mut parent : Array Nat := (List.range (n + 1)).toArray
  let mut forest := #[]
  let mut rest := #[]
  for j in List.range bonds.length do
    let (u, v) := bonds[j]!
    let ru := ufRoot parent u
    let rv := ufRoot parent v
    if ru == rv then
      rest := rest.push j
    else
      parent := parent.set! ru rv
      forest := forest.push j
  return (forest.toList, rest.toList)

/-- Peeling order of the forest: repeatedly remove a bond with a leaf end. -/
def peelForest (bonds : List (Nat × Nat)) (forest : List Nat) : List Nat × List Nat := Id.run do
  let mut remaining := forest
  let mut order := #[]
  let mut ends := #[]
  for _ in forest do
    let deg (a : Nat) := (remaining.filter fun j => bonds[j]!.1 == a || bonds[j]!.2 == a).length
    match remaining.find? (fun j => deg bonds[j]!.1 == 1 || deg bonds[j]!.2 == 1) with
    | none => break
    | some j =>
      let (u, v) := bonds[j]!
      order := order.push j
      ends := ends.push (if deg u == 1 then u else v)
      remaining := remaining.erase j
  return (order.toList, ends.toList)

/-- Inverse of a square matrix over GF(2) by Gauss-Jordan; `none` if singular. -/
def gf2Inverse (A : Array (Array Bool)) : Option (Array (Array Bool)) := Id.run do
  let k := A.size
  let mut M := A
  let mut I : Array (Array Bool) := (Array.range k).map fun i => (Array.range k).map (· == i)
  for c in List.range k do
    match (List.range' c (k - c)).find? (fun r => M[r]![c]!) with
    | none => return none
    | some p =>
      let rowM := M[p]!
      let rowI := I[p]!
      M := (M.set! p M[c]!).set! c rowM
      I := (I.set! p I[c]!).set! c rowI
      for r in List.range k do
        if r != c && M[r]![c]! then
          M := M.set! r (Array.zipWith xor M[r]! M[c]!)
          I := I.set! r (Array.zipWith xor I[r]! I[c]!)
  return some I

/-! ## canon

One line per written variant (a renumbering of a molecule):

    id variant | smiles | G labels | G bonds (u v label) | P labels | P bonds | order
      | G centers | P centers | G double bonds | P double bonds

`P` is the graph Rust parses back from the canonical string and `order[k]`
the atom of `G` written `k`-th (atom `k` of `P`). Both certificates
`G → P` and `P → G` must pass `Canon.checkIso` (sound: `checkIso_sound`) and
`CanonStereo.checkStereo` (tetrahedral centers, sound: `checkStereo_sound`),
`CanonEZ.checkEZ` (E/Z, sound: `checkEZ_sound`), and every variant of one
molecule must give the same string. -/

def lgraph (labels bonds : String) : Option Canon.LGraph := do
  let rec triples : List Nat → Option (List Canon.LBond)
    | [] => some []
    | u :: v :: l :: rest => do return (u, v, l) :: (← triples rest)
    | _ => none
  return { atoms := nums (words labels), bonds := ← triples (nums (words bonds)) }

/-- Centers field: `atom tag l1 l2 l3 l4 ,` repeated. -/
def centers (field : String) : Option (List CanonStereo.Center) :=
  if (words field).contains "UNSUPPORTED" then none else
  ((field.splitOn ",").map (nums ∘ words)).filter (· ≠ []) |>.mapM fun
    | [a, t, l1, l2, l3, l4] => some (a, [l1, l2, l3, l4], t == 1)
    | _ => none

/-- Double-bond field: `a b ra rb cis ,` repeated (`cis` 1 when `ra` and
`rb` are on the same side). -/
def ezFacts (field : String) : Option (List CanonEZ.Fact) :=
  if (words field).contains "UNSUPPORTED" then none else
  ((field.splitOn ",").map (nums ∘ words)).filter (· ≠ []) |>.mapM fun
    | [a, b, ra, rb, c] => some ⟨a, b, ra, rb, c == 1⟩
    | _ => none

open Graph.Canon in
def judgeCanon (line : String) : Except String (String × String × Nat × Nat) := do
  let [head, smi, gl, gb, pl, pb, ord, gc, pc, ge, pe] := line.splitOn "|" | throw s!"BAD_INPUT {line}"
  let id := (words head).headD ""
  let smi := smi.trimAscii.toString
  let (some G, some P) := (lgraph gl gb, lgraph pl pb) | throw s!"BAD_INPUT {id}"
  let order := (nums (words ord)).toArray
  let inv := order.foldl (init := (Array.replicate order.size 0, 0))
    (fun (acc, k) i => (acc.setIfInBounds i k, k + 1)) |>.1
  let f : Nat → Nat := fun i => inv.getD i 0
  let g : Nat → Nat := fun k => order.getD k 0
  if !checkIso G P f then throw s!"NOT_ISO_G_TO_P {words head}"
  if !checkIso P G g then throw s!"NOT_ISO_P_TO_G {words head}"
  let (some cG, some cP) := (centers gc, centers pc) | throw s!"BAD_INPUT {id} (centers)"
  if !CanonStereo.checkStereo cG cP f P.atoms.length then throw s!"NOT_STEREO_G_TO_P {words head}"
  if !CanonStereo.checkStereo cP cG g G.atoms.length then throw s!"NOT_STEREO_P_TO_G {words head}"
  let (some eG, some eP) := (ezFacts ge, ezFacts pe) | throw s!"BAD_INPUT {id} (double bonds)"
  if !CanonEZ.checkEZ G P eG eP f then throw s!"NOT_EZ_G_TO_P {words head}"
  if !CanonEZ.checkEZ P G eP eG g then throw s!"NOT_EZ_P_TO_G {words head}"
  return (id, smi, cG.length, eG.length)

def runCanon (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut mols := 0
  let mut variants := 0
  let mut last : Option (String × String) := none
  let mut seen : Std.HashMap String String := {}
  let mut shared := 0
  let mut stereoCenters := 0
  let mut stereoBonds := 0
  for line in lines do
    match judgeCanon line with
    | .error e => IO.println e; bugs := bugs + 1
    | .ok (id, smi, nc, ne) =>
      variants := variants + 1
      stereoCenters := stereoCenters + nc
      stereoBonds := stereoBonds + ne
      match last with
      | some (lid, lsmi) =>
        if lid == id then
          if lsmi != smi then
            IO.println s!"NOT_INVARIANT {id} {lsmi} {smi}"; bugs := bugs + 1
        else
          mols := mols + 1; last := some (id, smi)
      | none => mols := mols + 1; last := some (id, smi)
      if last.map (·.1) == some id && last.map (·.2) == some smi then
        match seen.get? smi with
        | some other => if other != id then shared := shared + 1; seen := seen.insert smi id
        | none => seen := seen.insert smi id
  IO.println s!"canon_molecules: {mols} variants: {variants} distinct_strings: {seen.size} tetrahedral_centers_checked: {stereoCenters} double_bonds_checked: {stereoBonds}"
  IO.println s!"inputs sharing a string with another input (all certified isomorphic): {shared}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 then 1 else 0

open Graph.CycleSpace in
def judgeCycleBasis (line : String) : Except String (Nat × Nat × Nat × List String) := do
  let fields := line.splitOn "|"
  let [head, bondStr, ringStr] := fields | throw s!"BAD_INPUT {line}"
  let [id, nStr] := words head | throw s!"BAD_INPUT {line}"
  let (some n, some bonds) := (nStr.toNat?, parsePairs (words bondStr))
    | throw s!"BAD_INPUT {id}"
  let rings := ((ringStr.splitOn ",").map (nums ∘ words)).filter (· ≠ [])
  let mut errors := []
  for r in rings do
    if !checkRing bonds r then errors := errors ++ [s!"NOT_RING {id} ring={r}"]
    else if !spaceOk bonds (ringVec bonds r) then errors := errors ++ [s!"NOT_IN_SPACE {id} ring={r}"]
  let (forest, K) := forestSplit n bonds
  let (order, ends) := peelForest bonds forest
  if rings.length != K.length then
    errors := errors ++ [s!"NOT_BASIS {id} rings={rings.length} cycle_rank={K.length}"]
    return (rings.length, K.length, 0, errors)
  let A : Array (Array Bool) :=
    (rings.map fun r => (K.map fun kc => ringVec bonds r kc).toArray).toArray
  match gf2Inverse A with
  | none =>
    errors := errors ++ [s!"NOT_BASIS {id} dependent rings"]
    return (rings.length, K.length, 0, errors)
  | some Binv =>
    let B : List V := Binv.toList.map fun row => fun j => row.getD j false
    if checkBasis bonds rings order ends K B then
      return (rings.length, K.length, 1, errors)
    else
      return (rings.length, K.length, 0,
        errors ++ [s!"CHECK_FAILED {id} (certificate rejected)"])

def runCycleBasis (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut rings := 0
  let mut rank := 0
  let mut proved := 0
  for line in lines do
    match judgeCycleBasis line with
    | .error e => IO.println e; bugs := bugs + 1
    | .ok (r, k, ok, errors) =>
      rings := rings + r; rank := rank + k; proved := proved + ok
      for e in errors do IO.println e; bugs := bugs + 1
  IO.println s!"cycle_basis_cases: {lines.size} rings: {rings} cycle_rank_total: {rank} certified_bases: {proved}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 || proved != lines.size then 1 else 0


/-! ## reachability upper bound -/

def reachNums (s : String) : List Nat :=
  if s == "-" then [] else nums (s.splitOn ",")

def reachEdges (s : String) : List (Nat × Nat) :=
  if s == "-" then [] else
    (s.splitOn ",").filterMap fun pair =>
      match pair.splitOn ":" with
      | [u, v] => do
        let u ← u.toNat?
        let v ← v.toNat?
        some (u, v)
      | _ => none

def runReach (lines : Array String) : IO UInt32 := do
  let mut cases := 0
  let mut searches := 0
  let mut bugs := 0
  for line in lines do
    match words line with
    | ["REACH", id, bound, labels, target, mapped, excluded, edges, allowed] =>
      cases := cases + 1
      if id == "search" then searches := searches + 1
      let labels := reachNums labels
      let mapped := reachNums mapped
      let excluded := reachNums excluded
      let edges := reachEdges edges
      let allowed := reachEdges allowed
      let reached := Reach.closure labels.length mapped excluded edges allowed
      if !Reach.closureCertificate labels.length mapped excluded edges allowed reached then
        IO.println s!"REACH_CERTIFICATE {id}"
        bugs := bugs + 1
      let computed := Reach.referenceBound labels (reachNums target) mapped excluded edges allowed
      if bound.toNat? != some computed then
        IO.println s!"REACH_MISMATCH {id} rust={bound} lean={computed}"
        bugs := bugs + 1
    | "REACH" :: _ =>
      IO.println "BAD_INPUT malformed reach record"
      bugs := bugs + 1
    | _ => pure ()
  IO.println s!"reach_cases: {cases} (search {searches})"
  IO.println s!"BUGS: {bugs}"
  return if cases - searches < 520 || searches < 512 || bugs > 0 then 1 else 0

/-! ## driver -/

partial def readLines (h : IO.FS.Stream) (acc : Array String) : IO (Array String) := do
  let line ← h.getLine
  if line.isEmpty then return acc
  readLines h (acc.push line)

def runEdit (lines : Array String) : IO UInt32 := do
  let mut s : EditState := {}
  let mut cases := 0
  for line in lines do
    let ws := words line
    if ws == ["end"] then cases := cases + 1
    s ← editLine s ws
  IO.println s!"cases: {cases}"
  IO.println s!"steps_pass: {s.counts[0]!}"
  IO.println s!"MISMATCH: {s.counts[1]!}"
  IO.println s!"BAD_INPUT: {s.counts[2]!}"
  return if s.counts[1]! + s.counts[2]! > 0 then 1 else 0

def runMcs (lines : Array String) : IO UInt32 := do
  let mut c : McsCase := {}
  let mut cases := 0
  let mut runs := 0
  let mut exh := 0
  let mut isos := 0
  let mut exactChecks := 0
  let mut bugs := 0
  let mut notes : List (String × Nat) := []
  for line in lines do
    let ws := words line
    if ws == ["end"] then
      let (vs, k, checked) := judgeMcs c
      exactChecks := exactChecks + checked
      cases := cases + 1
      runs := runs + c.runs.length
      exh := exh + (c.runs.filter (·.exhaustive)).length
      isos := isos + k
      for v in vs do
        if isBug v then
          bugs := bugs + 1
          IO.println s!"{v} case={c.id}"
        else
          let key := (v.splitOn " ").head!
          notes := match notes.lookup key with
            | some n => (key, n + 1) :: notes.filter (·.1 != key)
            | none => (key, 1) :: notes
      c := {}
    else
      c := mcsLine c ws
  IO.println s!"cases: {cases}"
  IO.println s!"runs: {runs} (exhaustive {exh})"
  IO.println s!"iso_to_planted: {isos}"
  if exactChecks > 0 then IO.println s!"exact_mcs: {exactChecks}"
  for (k, n) in notes do IO.println s!"{k}: {n}"
  IO.println s!"BUGS: {bugs}"
  return if bugs > 0 then 1 else 0

/-! `orbit`: lines `<id>|<pruned>|<exhaustive>`, the canonical string of the
orbit-pruned search and the smallest over every leaf of the unpruned tree
(`Graph.Orbit.pruned_min` says they agree). Verdict: `ORBIT_MISMATCH`. -/
def runOrbit (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut cases := 0
  for line in lines do
    match line.trimAscii.toString.splitOn "|" with
    | [id, pruned, exhaustive] =>
      cases := cases + 1
      if pruned != exhaustive then
        IO.println s!"ORBIT_MISMATCH {id} {pruned} {exhaustive}"
        bugs := bugs + 1
    | _ =>
      IO.println s!"BAD_INPUT {line}"
      bugs := bugs + 1
  IO.println s!"orbit_cases: {cases}"
  IO.println s!"BUGS: {bugs}"
  return if cases == 0 || bugs > 0 then 1 else 0

def main (args : List String) : IO UInt32 := do
  let lines ← readLines (← IO.getStdin) #[]
  match args with
  | ["edit"] => runEdit lines
  | ["mcs"] => runMcs lines
  | ["threshold"] => runThreshold lines
  | ["reach"] => runReach lines
  | ["screen"] => runScreen lines
  | ["screen-bonds"] => runScreenBonds lines
  | ["atom-screen"] => runAtomScreen lines
  | ["smarts-match"] => runSmartsMatch lines
  | ["ring-atoms"] => runRingAtoms lines
  | ["cycle-basis"] => runCycleBasis lines
  | ["canon"] => runCanon lines
  | ["orbit"] => runOrbit lines
  | _ => IO.eprintln "usage: graph-check edit|mcs|screen|screen-bonds|atom-screen|smarts-match|ring-atoms|cycle-basis|canon|orbit|reach < cases"; return 2
