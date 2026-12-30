import Geom.Rigid
import Geom.Smooth
import Geom.Mmff
import Geom.Angular
import Geom.Chiral
import Geom.Periodic

/-!
# Differential checker for 3D geometry

## `periodic`

Blocks written by `geom-diff-harness periodic` (all inputs dyadic, so the
printed decimals are exact):

    case <id>
    M <a: 3> <b: 3> <c: 3>          lattice rows
    c <cutoff>
    s <x> <y> <z>                   fractional site
    r <i> <j> <n: 3> <distance>     Rust `neighbors_within` entry
    m <i> <j> <n: 3> <distance>     Rust `minimum_image` from site i to j
    end

The images within the cutoff are enumerated exactly (`images`, proved
complete by `mem_images`). Verdicts: `MISSING`, `EXTRA`, `DUPLICATE`,
`WRONG_DISTANCE`, `NOT_MINIMAL`, `MIN_WRONG_DISTANCE`, `BAD_INPUT`.

## `rmsd`

One case per line, fields separated by `|`:

    <id> <n> | <xs: 3n rationals> | <ys> | <P: 9> <s: 3> | <Q: 9> <u: 3> |
    <G: 9 or empty> | <r1> <R1: 9> <t1: 3> | <r2> <R2: 9> <t2: 3>

`xs` is the mobile set, `ys` the reference; `(r1, R1, t1)` is Rust's
`align_coords(ys, xs)`. `(P, s)` and `(Q, u)` are exact proper rotations
(checked here) with translations, and `(r2, R2, t2)` is Rust's fit of the
moved sets `P xs + s` onto `Q ys + u`. `G`, when present, is a rotation that
was used to plant `ys` near `G xs`.

Verdicts (bugs are upper case, each fails the run):

* `NOT_PROPER`: a returned rotation is not orthogonal with determinant 1
  (to 1e-9);
* `NOT_ACHIEVED`: the returned motion does not give the returned RMSD;
* `NOT_OPTIMAL`: the RMSD is larger than one that a known proper motion
  attains (the identity or `G` with the centroid shift, `translate_attained`;
  in the moved frame `Q G Pᵀ`, as in `fits_moved`);
* `NOT_INVARIANT`: the two RMSDs differ, although `fits_invariant` says the
  sets of attainable values are equal;
* `BAD_INPUT`: unparsable line, or `P`, `Q`, `G` not exactly proper.

Tolerances are relative to the mean squared coordinate size (Rust works in
`f64`; Lean recomputes everything exactly).

## `smooth`

    <id> <n> <tol> <ok> | <input: n·n> | <output: n·n> | <witness: n·n or empty>

Raw `BoundsMatrix` data (upper bounds above the diagonal, lower below)
before and after Rust's `triangle_smooth_bounds(m, tol)`, which returned
`ok`. Inputs are dyadic, so Rust's arithmetic is exact. Verdicts:

* `REPLAY_MISMATCH`: Lean's `Smooth.smooth` on the same input gives a
  different result or a different `ok`;
* `WITNESS_EXCLUDED`: the witness distances (a metric satisfying the input
  bounds, checked here) violate Rust's output bounds, or Rust reported
  infeasibility although the witness exists (`smooth_sound`, `smooth_none`).

## `mmff`

Blocks written by `geom-diff-harness mmff-smiles`:

    case <id> <atoms> <distance-dielectric 0|1>
    x <atom> <x> <y> <z>
    b <i> <j> <r0> <kb> <r>          bond stretch
    v <i> <j> <R*> <eps> <r>         van der Waals
    e <i> <j> <charge-term> <s> <r>  electrostatics (s = 0.75 for 1-4)
    E <energy>
    g <atom> <gx> <gy> <gz>
    end

Each term is evaluated exactly with `Mmff.bondE`/`vdwE`/`eleConstE`/
`eleDistE` and its proved derivative `bondD`/`vdwD`/`eleConstD`/`eleDistD`
(`bond_deriv`, `vdw_deriv`, `ele_const_deriv`, `ele_dist_deriv`), at the
distance `r` Rust used. Then each `dE/dr` is spread onto the two atoms with
the chain-rule factor `(p_i − p_j)/r`. Terms are rounded to 1e-30 before
summing (exact sums of unrelated rationals grow without bound). Verdicts:

* `BAD_DISTANCE`: `r ≤ 0`, or `r²` differs from the squared coordinate
  distance by more than 1e-12 relative;
* `ENERGY_MISMATCH`: Rust's energy differs from the exact sum by more than
  1e-9 of the sum of absolute term values (plus 1e-9);
* `GRADIENT_MISMATCH`: a Rust gradient component differs from the exact one
  by more than 1e-9 of the sum of absolute contributions (plus 1e-9);
* `BAD_INPUT`: unparsable block.

## `angle`

Blocks written by `geom-diff-harness angle-smiles` (angle, stretch-bend,
out-of-plane and torsion terms with the lengths, angles and cosines Rust
evaluates them at). The geometry values are checked against the coordinates,
each term is evaluated exactly with `Angular.angleE`/`linearE`/`stbnE`/
`torsionE`/`oopE`, and the gradient of the first three is built from the proved
derivatives, `Angular.dcos` (`cos_deriv`) and `Angular.torsionGrad`
(`torsion_chain`). Verdicts:

* `BAD_GEOMETRY`: a length, angle or cosine does not match the coordinates;
* `ENERGY_MISMATCH`, `OOP_MISMATCH`: Rust's energy differs from the exact sum
  by more than 1e-9 of the sum of absolute term values (plus 1e-9);
* `GRADIENT_MISMATCH`: a Rust gradient component differs from the exact one by
  more than 1e-8 of the sum of absolute contributions (plus 1e-8);
* `BAD_INPUT`: unparsable block.

## `chiral`

Blocks written by `geom-diff-harness chiral-smiles`:

    case <id> <atoms> <det: 1|-1>
    P <9 rationals> <t: 3>
    x <atom> <x> <y> <z>
    c <atom> <n1> <n2> <n3> <n4>
    d <a1> <a2> <subs of a1> ; <subs of a2>
    L <atom> <code>          Rust labels on the original coordinates
    M <atom> <code>          Rust labels on P x + t
    end

`P` must be exactly orthogonal with the stated determinant. A tetrahedral
centre is *robust* when the exact signed volume of its neighbours is at
least 1e-3 Å³ in size; a double bond is robust when, for every pair of
substituents, `|n1 · n2| ≥ 1e-3` and `|n1|², |n2|² ≥ 1e-6`. Rust's input
differs from the exact moved points only by `f64` rounding, so by
`vol_affine` and `dihedral_dot_motion` a robust centre's R/S must be kept
when `det P = 1` and swapped when `det P = −1`, and a robust bond's E/Z must
be kept. Verdicts:

* `RS_NOT_KEPT`, `RS_NOT_SWAPPED`, `EZ_CHANGED`: a robust label moved the
  wrong way, or was present on one side only;
* `BAD_INPUT`: unparsable block, or `P` not orthogonal with that determinant.
-/
open Geom

def words (line : String) : List String :=
  (line.trimAscii.toString.splitOn " ").filter (· ≠ "")

def pow10 : Nat → Nat
  | 0 => 1
  | n + 1 => 10 * pow10 n

/-- `a/b`, an integer, or a plain decimal (`-12.5`, as Rust prints `f64`). -/
def parseRat0 (s : String) : Option Rat :=
  match s.splitOn "/" with
  | [a, b] => do
    let n ← a.toInt?
    let d ← b.toNat?
    if d == 0 then none else some ((n : Rat) / (d : Rat))
  | [a] =>
    let (neg, body) := if a.startsWith "-" then (true, (a.drop 1).toString) else (false, a)
    match body.splitOn "." with
    | [i] => do let v ← i.toNat?; some (if neg then -(v : Rat) else v)
    | [i, f] => do
      let iv ← (if i.isEmpty then some 0 else i.toNat?)
      let fv ← (if f.isEmpty then some 0 else f.toNat?)
      let v : Rat := (iv : Rat) + (fv : Rat) / (pow10 f.length : Rat)
      some (if neg then -v else v)
    | _ => none
  | _ => none

/-- `parseRat0`, plus Rust's exponent form (`1.5e-7`). -/
def parseRat (s : String) : Option Rat :=
  match s.splitOn "e" with
  | [m] => parseRat0 m
  | [m, e] => do
    let v ← parseRat0 m
    let k ← e.toInt?
    let p : Rat := (pow10 k.natAbs : Rat)
    some (if k < 0 then v / p else v * p)
  | _ => none

def rats (ws : List String) : Option (List Rat) := ws.mapM parseRat

def toPts : List Rat → Option (List V3)
  | [] => some []
  | a :: b :: c :: rest => (⟨a, b, c⟩ :: ·) <$> toPts rest
  | _ => none

def toM3 : List Rat → Option M3
  | [a, b, c, d, e, f, g, h, i] => some ⟨a, b, c, d, e, f, g, h, i⟩
  | _ => none

def isId (m : M3) : Bool :=
  m.a == 1 && m.b == 0 && m.c == 0 && m.d == 0 && m.e == 1 && m.f == 0 &&
    m.g == 0 && m.h == 0 && m.i == 1

/-- Exact `Rot`, decided. -/
def rotB (R : M3) : Bool := isId (R.T.mul R) && isId (R.mul R.T) && R.det == 1

/-- Approximate value for messages. -/
def Rat.toFloat (x : Rat) : Float := Float.ofInt x.num / Float.ofNat x.den

def absQ (x : Rat) : Rat := if x < 0 then -x else x

def nearId (m : M3) (tol : Rat) : Bool :=
  [m.a - 1, m.b, m.c, m.d, m.e - 1, m.f, m.g, m.h, m.i - 1].all (absQ · ≤ tol)

/-- Minimum SSD over translations for rotation `R`, times `n`:
`n Σ|dᵢ|² − |Σ dᵢ|²` with `dᵢ = R xᵢ − yᵢ` (`translate_attained`). -/
def centeredScaled (R : M3) (xs ys : List V3) : Rat :=
  let ds := (xs.zip ys).map fun (x, y) => (R.app x).sub y
  ds.length * nsqSum ds - (vsum ds).nsq

def meanSq (xs : List V3) : Rat :=
  if xs.isEmpty then 0 else nsqSum xs / xs.length

structure Fit where
  r : Rat
  R : M3
  t : V3

def parseFit : List String → Option Fit
  | r :: rest => do
    let vs ← rats rest
    match vs with
    | [a, b, c, d, e, f, g, h, i, x, y, z] =>
      some ⟨← parseRat r, ⟨a, b, c, d, e, f, g, h, i⟩, ⟨x, y, z⟩⟩
    | _ => none
  | [] => none

def parseMotion (ws : List String) : Option (M3 × V3) := do
  let vs ← rats ws
  match vs with
  | [a, b, c, d, e, f, g, h, i, x, y, z] => some (⟨a, b, c, d, e, f, g, h, i⟩, ⟨x, y, z⟩)
  | _ => none

/-- Checks of one fit of `xs` onto `ys`; `known` are rotations a proper
motion is known to attain with (identity and planted ones). -/
def judgeFit (id tag : String) (xs ys : List V3) (fit : Fit) (known : List M3) :
    List String × Rat := Id.run do
  let n : Rat := xs.length
  let tol : Rat := (1 + meanSq xs + meanSq ys) / 100000000
  let r2 := fit.r * fit.r
  let mut out := []
  if !(nearId (fit.R.T.mul fit.R) (1 / 1000000000) && absQ (fit.R.det - 1) ≤ 1 / 1000000000) then
    out := out ++ [s!"NOT_PROPER {id} {tag}"]
  let achieved := ssd (xs.map (motion fit.R fit.t)) ys / n
  if absQ (achieved - r2) > tol then
    out := out ++ [s!"NOT_ACHIEVED {id} {tag} rmsd²={r2.toFloat} motion gives {achieved.toFloat}"]
  for G in known do
    let best := centeredScaled G xs ys / (n * n)
    if r2 > best + tol then
      out := out ++ [s!"NOT_OPTIMAL {id} {tag} rmsd²={r2.toFloat} > {best.toFloat}"]
  return (out, tol)

def judgeRmsd (line : String) : List String := Id.run do
  let fields := (line.splitOn "|").map words
  let [[id, nS], xsW, ysW, pW, qW, gW, f1W, f2W] := fields
    | return [s!"BAD_INPUT {line.take 60}"]
  let some n := nS.toNat? | return [s!"BAD_INPUT {id}"]
  let (some xs, some ys) := ((rats xsW).bind toPts, (rats ysW).bind toPts)
    | return [s!"BAD_INPUT {id} points"]
  let (some (P, s), some (Q, u), some f1, some f2) :=
      (parseMotion pW, parseMotion qW, parseFit f1W, parseFit f2W)
    | return [s!"BAD_INPUT {id} motions"]
  if xs.length != n || ys.length != n || n == 0 then return [s!"BAD_INPUT {id} size"]
  let planted ← if gW.isEmpty then pure none else
    match (rats gW).bind toM3 with
    | some G => pure (some G)
    | none => return [s!"BAD_INPUT {id} planted"]
  if !rotB P || !rotB Q || !(planted.map rotB |>.getD true) then
    return [s!"BAD_INPUT {id} rotation not exact"]
  let xs2 := xs.map (motion P s)
  let ys2 := ys.map (motion Q u)
  let known1 := M3.id :: planted.toList
  -- `fits_moved`: G attains in the original frame, Q G Pᵀ in the moved one.
  let known2 := M3.id :: (planted.map fun G => Q.mul (G.mul P.T)).toList
  let (out1, tol1) := judgeFit id "original" xs ys f1 known1
  let (out2, tol2) := judgeFit id "moved" xs2 ys2 f2 known2
  let mut out := out1 ++ out2
  let tol := max tol1 tol2
  if absQ (f1.r * f1.r - f2.r * f2.r) > tol then
    out := out ++ [s!"NOT_INVARIANT {id} {f1.r.toFloat} vs {f2.r.toFloat}"]
  return out

def runRmsd (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut planted := 0
  let mut points := 0
  for line in lines do
    let fs := (line.splitOn "|").map words
    if let [[_, n], _, _, _, _, g, _, _] := fs then
      points := points + n.toNat!
      if !g.isEmpty then planted := planted + 1
    for verdict in judgeRmsd line do
      IO.println verdict
      bugs := bugs + 1
  IO.println s!"rmsd_cases: {lines.size} planted: {planted} points: {points}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 then 1 else 0


/-! ## smooth -/

def metricB (n : Nat) (d : Nat → Nat → Rat) : Bool :=
  (List.range n).all fun i => (List.range n).all fun j =>
    0 ≤ d i j && d i j == d j i &&
      (List.range n).all fun k => d i j ≤ d i k + d k j

def boundedB (n : Nat) (d : Nat → Nat → Rat) (m : Smooth.Mat) : Bool :=
  (List.range n).all fun i => (List.range n).all fun j =>
    i == j || (Smooth.lower m i j ≤ d i j && d i j ≤ Smooth.upper m i j)

def judgeSmooth (line : String) : List String := Id.run do
  let fields := (line.splitOn "|").map words
  let [[id, nS, tolS, okS], inW, outW, wW] := fields
    | return [s!"BAD_INPUT {line.take 60}"]
  let (some n, some tol) := (nS.toNat?, parseRat tolS) | return [s!"BAD_INPUT {id}"]
  let (some input, some output) := (rats inW, rats outW) | return [s!"BAD_INPUT {id}"]
  if input.length != n * n || output.length != n * n then return [s!"BAD_INPUT {id} size"]
  let ok := okS == "1"
  let m : Smooth.Mat := ⟨n, input.toArray⟩
  let mut out := []
  match Smooth.smooth n tol m with
  | some m' =>
    if !ok then out := out ++ [s!"REPLAY_MISMATCH {id} rust failed, Lean smoothed"]
    else if m'.data.toList != output then out := out ++ [s!"REPLAY_MISMATCH {id} bounds differ"]
  | none => if ok then out := out ++ [s!"REPLAY_MISMATCH {id} rust smoothed, Lean failed"]
  if !wW.isEmpty then
    let some w := rats wW | return out ++ [s!"BAD_INPUT {id} witness"]
    let wa := w.toArray
    let d := fun i j => wa.getD (i * n + j) 0
    if w.length != n * n || !metricB n d || !boundedB n d m || tol > 1 then
      return out ++ [s!"BAD_INPUT {id} witness is not a metric within the input bounds"]
    if !ok then out := out ++ [s!"WITNESS_EXCLUDED {id} rust reports infeasible bounds"]
    else if !boundedB n d ⟨n, output.toArray⟩ then
      out := out ++ [s!"WITNESS_EXCLUDED {id} smoothed bounds cut off the witness"]
  return out

def runSmooth (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut witnessed := 0
  let mut failed := 0
  for line in lines do
    if let [[_, _, _, ok], _, _, w] := (line.splitOn "|").map words then
      if !w.isEmpty then witnessed := witnessed + 1
      if ok == "0" then failed := failed + 1
    for verdict in judgeSmooth line do
      IO.println verdict
      bugs := bugs + 1
  IO.println s!"smooth_cases: {lines.size} with_witness: {witnessed} infeasible: {failed}"
  IO.println s!"BUGS: {bugs}"
  return if lines.isEmpty || bugs > 0 then 1 else 0

def rnd (x : Rat) : Rat := ((x * (pow10 30 : Rat)).floor : Rat) / (pow10 30 : Rat)

structure MmffAcc where
  e : Rat := 0
  eAbs : Rat := 0
  g : Array Rat
  gAbs : Array Rat
  bad : List String := []

/-- Add one pair term with energy `en` and `dE/dr = d` at distance `r`. -/
def MmffAcc.add (acc : MmffAcc) (pts : Array V3) (i j : Nat) (r en d : Rat) (tag : String) :
    MmffAcc := Id.run do
  let some pi := pts[i]? | return { acc with bad := s!"BAD_INPUT atom {i}" :: acc.bad }
  let some pj := pts[j]? | return { acc with bad := s!"BAD_INPUT atom {j}" :: acc.bad }
  let dv : List Rat := [pi.x - pj.x, pi.y - pj.y, pi.z - pj.z]
  let d2 := dv.foldl (fun s t => s + t * t) 0
  let mut acc := acc
  if r ≤ 0 || absQ (r * r - d2) > (1 + d2) / 1000000000000 then
    acc := { acc with bad := s!"BAD_DISTANCE {tag} {i} {j}" :: acc.bad }
    return acc
  let en := rnd en
  acc := { acc with e := acc.e + en, eAbs := acc.eAbs + absQ en }
  for k in [0, 1, 2] do
    let c := rnd (d * dv[k]! / r)
    acc := { acc with
      g := (acc.g.modify (3 * i + k) (· + c)).modify (3 * j + k) (· - c)
      gAbs := (acc.gAbs.modify (3 * i + k) (· + absQ c)).modify (3 * j + k) (· + absQ c) }
  return acc

def judgeMmff (block : List (List String)) : List String := Id.run do
  let some ("case" :: id :: nStr :: dd :: []) := block.head? | return ["BAD_INPUT header"]
  let some n := nStr.toNat? | return [s!"BAD_INPUT {id}"]
  let distance := dd == "1"
  let mut pts : Array V3 := Array.replicate n ⟨0, 0, 0⟩
  for ws in block do
    if let "x" :: a :: rest := ws then
      match a.toNat?, rats rest with
      | some a, some [x, y, z] => if a < n then pts := pts.set! a ⟨x, y, z⟩
      | _, _ => return [s!"BAD_INPUT {id} x"]
  let mut acc : MmffAcc := { g := Array.replicate (3 * n) 0, gAbs := Array.replicate (3 * n) 0 }
  let mut rustE : Option Rat := none
  let mut rustG : Array Rat := Array.replicate (3 * n) 0
  for ws in block do
    match ws with
    | "b" :: i :: j :: rest =>
      match i.toNat?, j.toNat?, rats rest with
      | some i, some j, some [r0, kb, r] =>
        acc := acc.add pts i j r (Mmff.bondE r0 kb r) (Mmff.bondD r0 kb r) "bond"
      | _, _, _ => return [s!"BAD_INPUT {id} b"]
    | "v" :: i :: j :: rest =>
      match i.toNat?, j.toNat?, rats rest with
      | some i, some j, some [R, eps, r] =>
        if R ≤ 0 then return [s!"BAD_INPUT {id} R*"]
        acc := acc.add pts i j r (Mmff.vdwE R eps r) (Mmff.vdwD R eps r) "vdw"
      | _, _, _ => return [s!"BAD_INPUT {id} v"]
    | "e" :: i :: j :: rest =>
      match i.toNat?, j.toNat?, rats rest with
      | some i, some j, some [q, sc, r] =>
        acc := if distance then
          acc.add pts i j r (Mmff.eleDistE q sc r) (Mmff.eleDistD q sc r) "ele"
        else acc.add pts i j r (Mmff.eleConstE q sc r) (Mmff.eleConstD q sc r) "ele"
      | _, _, _ => return [s!"BAD_INPUT {id} e"]
    | ["E", e] => rustE := parseRat e
    | "g" :: a :: rest =>
      match a.toNat?, rats rest with
      | some a, some [x, y, z] =>
        if a < n then
          rustG := ((rustG.set! (3 * a) x).set! (3 * a + 1) y).set! (3 * a + 2) z
      | _, _ => return [s!"BAD_INPUT {id} g"]
    | _ => pure ()
  let mut out := acc.bad.reverse.map (s!"{·} {id}")
  let some e := rustE | return out ++ [s!"BAD_INPUT {id} E"]
  if absQ (e - acc.e) > (1 + acc.eAbs) / 1000000000 then
    out := out ++ [s!"ENERGY_MISMATCH {id} rust={e.toFloat} exact={acc.e.toFloat}"]
  for k in [0:3 * n] do
    if absQ (rustG[k]! - acc.g[k]!) > (1 + acc.gAbs[k]!) / 1000000000 then
      out := out ++ [s!"GRADIENT_MISMATCH {id} atom={k / 3} axis={k % 3} " ++
        s!"rust={rustG[k]!.toFloat} exact={acc.g[k]!.toFloat}"]
      break
  return out

def runMmff (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut cases := 0
  let mut terms := 0
  let mut block : List (List String) := []
  for line in lines do
    let ws := words line
    if ws == ["end"] then
      cases := cases + 1
      let blk := block.reverse
      terms := terms + (blk.filter fun w => w.head? ∈ [some "b", some "v", some "e"]).length
      for verdict in judgeMmff blk do
        IO.println verdict
        bugs := bugs + 1
      block := []
    else
      block := ws :: block
  IO.println s!"mmff_cases: {cases} pair_terms: {terms}"
  IO.println s!"BUGS: {bugs}"
  return if cases == 0 || bugs > 0 then 1 else 0

/-! ### `angle` -/

open Geom.Angular

/-- π to 30 places. -/
def piQ : Rat := (3141592653589793238462643383279 : Rat) / (pow10 30 : Rat)
def r2d : Rat := 180 / piQ
def d2r : Rat := piQ / 180
def mdyne : Rat := 1439325 / 10000
def cbend : Rat := -6981317 / 1000000000

structure AngleAcc where
  e : Rat := 0
  eAbs : Rat := 0
  o : Rat := 0
  oAbs : Rat := 0
  g : Array Rat
  gAbs : Array Rat
  bad : List String := []

def near (a b : Rat) : Bool := absQ (a - b) ≤ (1 + absQ b) / 1000000000

def AngleAcc.energy (acc : AngleAcc) (x : Rat) : AngleAcc :=
  let x := rnd x
  { acc with e := acc.e + x, eAbs := acc.eAbs + absQ x }

def AngleAcc.push (acc : AngleAcc) (i : Nat) (v : Angular.V) : AngleAcc := Id.run do
  let mut acc := acc
  for (k, x) in [(0, v.x), (1, v.y), (2, v.z)] do
    let x := rnd x
    acc := { acc with
      g := acc.g.modify (3 * i + k) (· + x), gAbs := acc.gAbs.modify (3 * i + k) (· + absQ x) }
  return acc

def toV (p : V3) : Angular.V := ⟨p.x, p.y, p.z⟩
def vr (v : Angular.V) : Angular.V := ⟨rnd v.x, rnd v.y, rnd v.z⟩

/-- Lengths, angle and cosine of the angle at `j`, checked against `u`, `v`. -/
def angleOk (u v : Angular.V) (t c s a b : Rat) : Bool :=
  near (a * a) (V.dot u u) && near (b * b) (V.dot v v) && near (c * (a * b)) (V.dot u v) &&
    near (s * s) (1 - c * c) && s > 0 &&
    (Float.cos (Rat.toFloat t) - Rat.toFloat c).abs < 1e-9

def judgeAngle (block : List (List String)) : List String := Id.run do
  let some ("case" :: id :: nStr :: []) := block.head? | return ["BAD_INPUT header"]
  let some n := nStr.toNat? | return [s!"BAD_INPUT {id}"]
  let mut pts : Array Angular.V := Array.replicate n ⟨0, 0, 0⟩
  for ws in block do
    if let "x" :: a :: rest := ws then
      match a.toNat?, rats rest with
      | some a, some [x, y, z] => if a < n then pts := pts.set! a ⟨x, y, z⟩
      | _, _ => return [s!"BAD_INPUT {id} x"]
  let at_ := fun (i : Nat) => pts.getD i ⟨0, 0, 0⟩
  let idx := fun (ws : List String) => ws.mapM String.toNat?
  let mut acc : AngleAcc := { g := Array.replicate (3 * n) 0, gAbs := Array.replicate (3 * n) 0 }
  let mut rustE : Option Rat := none
  let mut rustO : Option Rat := none
  let mut rustG : Array Rat := Array.replicate (3 * n) 0
  for ws in block do
    match ws with
    | "a" :: i :: j :: k :: rest =>
      match idx [i, j, k], rats rest with
      | some [i, j, k], some [theta0, ka, linear, t, c, s, a, b] =>
        let u := V.sub (at_ i) (at_ j)
        let v := V.sub (at_ k) (at_ j)
        if !angleOk u v t c s a b then acc := { acc with bad := "BAD_GEOMETRY a" :: acc.bad }
        let isLinear := linear == 1
        let c2 := mdyne * d2r * d2r
        acc := acc.energy (if isLinear then linearE mdyne ka c
          else angleE r2d c2 cbend ka theta0 t)
        let dEdt := if isLinear then -(mdyne * ka) * s
          else angleD r2d c2 cbend ka theta0 t
        let w := dEdt / -s
        let gi := vr (V.smul w (dcos u v a b c))
        let gk := vr (V.smul w (dcos v u b a c))
        acc := ((acc.push i gi).push k gk).push j (V.smul (-1) (V.add gi gk))
      | _, _ => return [s!"BAD_INPUT {id} a"]
    | "s" :: i :: j :: k :: rest =>
      match idx [i, j, k], rats rest with
      | some [i, j, k], some [r1, r2, theta0, k1, k2, t, c, s, a, b] =>
        let u := V.sub (at_ i) (at_ j)
        let v := V.sub (at_ k) (at_ j)
        if !angleOk u v t c s a b then acc := { acc with bad := "BAD_GEOMETRY s" :: acc.bad }
        let c5 := mdyne * d2r
        acc := acc.energy (stbnE r2d c5 theta0 r1 r2 k1 k2 t a b)
        let w := stbnDt r2d c5 r1 r2 k1 k2 a b / -s
        let d1 := stbnD1 r2d c5 theta0 k1 t
        let d2 := stbnD2 r2d c5 theta0 k2 t
        let gi := vr (V.add (V.smul w (dcos u v a b c)) (V.smul (d1 / a) u))
        let gk := vr (V.add (V.smul w (dcos v u b a c)) (V.smul (d2 / b) v))
        acc := ((acc.push i gi).push k gk).push j (V.smul (-1) (V.add gi gk))
      | _, _ => return [s!"BAD_INPUT {id} s"]
    | "t" :: i :: j :: k :: l :: rest =>
      match idx [i, j, k, l], rats rest with
      | some [i, j, k, l], some [v1, v2, v3, c, d0, d1] =>
        let r0 := V.sub (at_ i) (at_ j)
        let r1 := V.sub (at_ k) (at_ j)
        let r2 := V.smul (-1) r1
        let r3 := V.sub (at_ l) (at_ k)
        let t0 := V.cross r0 r1
        let t1 := V.cross r2 r3
        if !(near (d0 * d0) (V.dot t0 t0) && near (d1 * d1) (V.dot t1 t1) &&
            near (c * (d0 * d1)) (V.dot t0 t1)) then
          acc := { acc with bad := "BAD_GEOMETRY t" :: acc.bad }
        acc := acc.energy (torsionE v1 v2 v3 c)
        let w := torsionD v1 v2 v3 c
        let g := torsionGrad (vr (dcos t0 t1 d0 d1 c)) (vr (dcos t1 t0 d1 d0 c)) r0 r1 r2 r3
        acc := (((acc.push i (V.smul w g.1)).push j (V.smul w g.2.1)).push k
          (V.smul w g.2.2.1)).push l (V.smul w g.2.2.2)
      | _, _ => return [s!"BAD_INPUT {id} t"]
    | "o" :: i :: j :: k :: l :: rest =>
      match idx [i, j, k, l], rats rest with
      | some [i, j, k, l], some [koop, chi, a, b, d, m] =>
        let u := V.sub (at_ i) (at_ j)
        let v := V.sub (at_ k) (at_ j)
        let w := V.sub (at_ l) (at_ j)
        let nv := V.cross u v
        if !(near (a * a) (V.dot u u) && near (b * b) (V.dot v v) && near (d * d) (V.dot w w) &&
            near (m * m) (V.dot nv nv) &&
            (Float.sin (Rat.toFloat chi) - Rat.toFloat (V.dot nv w / (m * d))).abs < 1e-9) then
          acc := { acc with bad := "BAD_GEOMETRY o" :: acc.bad }
        let x := rnd (oopE r2d (mdyne * d2r * d2r) koop chi)
        acc := { acc with o := acc.o + x, oAbs := acc.oAbs + absQ x }
      | _, _ => return [s!"BAD_INPUT {id} o"]
    | ["E", e] => rustE := parseRat e
    | ["O", e] => rustO := parseRat e
    | "g" :: a :: rest =>
      match a.toNat?, rats rest with
      | some a, some [x, y, z] =>
        if a < n then
          rustG := ((rustG.set! (3 * a) x).set! (3 * a + 1) y).set! (3 * a + 2) z
      | _, _ => return [s!"BAD_INPUT {id} g"]
    | _ => pure ()
  let mut out := acc.bad.reverse.map (s!"{·} {id}")
  let (some e, some o) := (rustE, rustO) | return out ++ [s!"BAD_INPUT {id} energy"]
  if absQ (e - acc.e) > (1 + acc.eAbs) / 1000000000 then
    out := out ++ [s!"ENERGY_MISMATCH {id} rust={Rat.toFloat e} exact={Rat.toFloat acc.e}"]
  if absQ (o - acc.o) > (1 + acc.oAbs) / 1000000000 then
    out := out ++ [s!"OOP_MISMATCH {id} rust={Rat.toFloat o} exact={Rat.toFloat acc.o}"]
  for k in [0:3 * n] do
    if absQ (rustG[k]! - acc.g[k]!) > (1 + acc.gAbs[k]!) / 100000000 then
      out := out ++ [s!"GRADIENT_MISMATCH {id} atom={k / 3} axis={k % 3} " ++
        s!"rust={Rat.toFloat rustG[k]!} exact={Rat.toFloat acc.g[k]!}"]
      break
  return out

def runAngle (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut cases := 0
  let mut terms := 0
  let mut block : List (List String) := []
  for line in lines do
    let ws := words line
    if ws == ["end"] then
      cases := cases + 1
      let blk := block.reverse
      terms := terms +
        (blk.filter fun w => w.head? ∈ [some "a", some "s", some "t", some "o"]).length
      for verdict in judgeAngle blk do
        IO.println verdict
        bugs := bugs + 1
      block := []
    else
      block := ws :: block
  IO.println s!"angle_cases: {cases} terms: {terms}"
  IO.println s!"BUGS: {bugs}"
  return if cases == 0 || bugs > 0 then 1 else 0

def swapRS : String → String
  | "R" => "S"
  | "S" => "R"
  | c => c

def lookup (xs : List (Nat × String)) (a : Nat) : Option String :=
  (xs.find? (·.1 == a)).map (·.2)

def judgeChiral (block : List (List String)) : List String × Nat × Nat := Id.run do
  let some ("case" :: id :: nStr :: detStr :: []) := block.head? | return (["BAD_INPUT header"], 0, 0)
  let some n := nStr.toNat? | return ([s!"BAD_INPUT {id}"], 0, 0)
  let some det := detStr.toInt? | return ([s!"BAD_INPUT {id}"], 0, 0)
  let mut pts : Array V3 := Array.replicate n ⟨0, 0, 0⟩
  let mut motionOk := false
  let mut L : List (Nat × String) := []
  let mut M : List (Nat × String) := []
  for ws in block do
    match ws with
    | "P" :: rest =>
      match rats rest with
      | some (a :: b :: c :: d :: e :: f :: g :: h :: i :: _) =>
        let P : M3 := ⟨a, b, c, d, e, f, g, h, i⟩
        motionOk := isId (P.T.mul P) && P.det == (det : Rat)
      | _ => pure ()
    | "x" :: a :: rest =>
      match a.toNat?, rats rest with
      | some a, some [x, y, z] => if a < n then pts := pts.set! a ⟨x, y, z⟩
      | _, _ => return ([s!"BAD_INPUT {id} x"], 0, 0)
    | ["L", a, c] => if let some a := a.toNat? then L := (a, c) :: L
    | ["M", a, c] => if let some a := a.toNat? then M := (a, c) :: M
    | _ => pure ()
  if !motionOk || !(det == 1 || det == -1) then return ([s!"BAD_INPUT {id} motion"], 0, 0)
  let pt (k : String) : V3 := match k.toNat? with
    | some k => pts.getD k ⟨0, 0, 0⟩
    | none => ⟨0, 0, 0⟩
  let mut out : List String := []
  let mut robustRS := 0
  let mut robustEZ := 0
  for ws in block do
    match ws with
    | ["c", a, n1, n2, n3, n4] =>
      let some a := a.toNat? | continue
      let v := vol (pt n1) (pt n2) (pt n3) (pt n4)
      let l := lookup L a
      let m := lookup M a
      let isRS : Option String → Bool := fun c => c == some "R" || c == some "S"
      if absQ v < 1 / 1000 || !(isRS l || isRS m) then continue
      robustRS := robustRS + 1
      if det == 1 && l != m then
        out := s!"RS_NOT_KEPT {id} atom={a} original={l} moved={m}" :: out
      if det == -1 && l.map swapRS != m then
        out := s!"RS_NOT_SWAPPED {id} atom={a} original={l} mirrored={m}" :: out
    | "d" :: a1 :: a2 :: rest =>
      let some a1n := a1.toNat? | continue
      let s1 := rest.takeWhile (· ≠ ";")
      let s2 := (rest.dropWhile (· ≠ ";")).drop 1
      let mut robust := !s1.isEmpty && !s2.isEmpty
      for h1 in s1 do
        for h2 in s2 do
          let n1 := ((pt h1).sub (pt a1)).cross ((pt a2).sub (pt a1))
          let n2 := ((pt h2).sub (pt a2)).cross ((pt a2).sub (pt a1))
          if absQ (dihedralDot (pt a1) (pt a2) (pt h1) (pt h2)) < 1 / 1000 ||
              n1.nsq < 1 / 1000000 || n2.nsq < 1 / 1000000 then robust := false
      let l := lookup L a1n
      let m := lookup M a1n
      let isEZ : Option String → Bool := fun c => c == some "E" || c == some "Z"
      if !robust || !(isEZ l || isEZ m) then continue
      robustEZ := robustEZ + 1
      if l != m then
        out := s!"EZ_CHANGED {id} atom={a1n} original={l} moved={m}" :: out
    | _ => pure ()
  return (out.reverse, robustRS, robustEZ)

def runChiral (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut cases := 0
  let mut rs := 0
  let mut ez := 0
  let mut mirrored := 0
  let mut block : List (List String) := []
  for line in lines do
    let ws := words line
    if ws == ["end"] then
      cases := cases + 1
      let blk := block.reverse
      if let some ("case" :: _ :: _ :: "-1" :: []) := blk.head? then mirrored := mirrored + 1
      let (verdicts, r, e) := judgeChiral blk
      rs := rs + r
      ez := ez + e
      for verdict in verdicts do
        IO.println verdict
        bugs := bugs + 1
      block := []
    else
      block := ws :: block
  IO.println s!"chiral_cases: {cases} mirrored: {mirrored} robust_rs: {rs} robust_ez: {ez}"
  IO.println s!"BUGS: {bugs}"
  return if cases == 0 || bugs > 0 then 1 else 0

/-! ### periodic -/

open Geom.Periodic in
/-- Cross product, for the reciprocal rows. -/
def crossV (u v : V3) : V3 :=
  ⟨u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x⟩

open Geom.Periodic in
def recipOf (a : Lattice) : Option Lattice :=
  let det := V3.dot a.a1 (crossV a.a2 a.a3)
  if det == 0 then none
  else some ⟨V3.smul (1 / det) (crossV a.a2 a.a3), V3.smul (1 / det) (crossV a.a3 a.a1),
    V3.smul (1 / det) (crossV a.a1 a.a2)⟩

open Geom.Periodic in
def recipB (a b : Lattice) : Bool :=
  [V3.dot a.a1 b.a1, V3.dot a.a2 b.a2, V3.dot a.a3 b.a3].all (· == 1) &&
    [V3.dot a.a1 b.a2, V3.dot a.a1 b.a3, V3.dot a.a2 b.a1, V3.dot a.a2 b.a3,
      V3.dot a.a3 b.a1, V3.dot a.a3 b.a2].all (· == 0)

/-- An integer `H ≥ 0` with `q ≤ H²` (`q ≥ 0`). -/
partial def upperSqrt (q : Rat) (h : Nat := 1) : Rat :=
  if q ≤ (h : Rat) * (h : Rat) then (h : Rat) else upperSqrt q (h + 1)

open Geom.Periodic in
/-- The box for one pair, checked against the hypotheses of `Box`. -/
def boxOf (b : Lattice) (c2 : Rat) (raw : V3) : Option ((Int × Int × Int) × (Int × Int × Int)) :=
  let h1 := upperSqrt (c2 * V3.nsq b.a1)
  let h2 := upperSqrt (c2 * V3.nsq b.a2)
  let h3 := upperSqrt (c2 * V3.nsq b.a3)
  let lo := ((-h1 - raw.x).floor, (-h2 - raw.y).floor, (-h3 - raw.z).floor)
  let hi := ((h1 - raw.x).ceil, (h2 - raw.y).ceil, (h3 - raw.z).ceil)
  let ok (h q raw : Rat) (lo hi : Int) : Bool :=
    decide (0 ≤ h) && decide (q ≤ h * h) && decide ((lo : Rat) ≤ -h - raw) &&
      decide (h - raw ≤ (hi : Rat))
  if ok h1 (c2 * V3.nsq b.a1) raw.x lo.1 hi.1 && ok h2 (c2 * V3.nsq b.a2) raw.y lo.2.1 hi.2.1 &&
      ok h3 (c2 * V3.nsq b.a3) raw.z lo.2.2 hi.2.2 then some (lo, hi) else none

structure NEntry where
  i : Nat
  j : Nat
  n : Int × Int × Int
  d : Rat

def parseEntry : List String → Option NEntry
  | [i, j, x, y, z, d] => do
    some ⟨← i.toNat?, ← j.toNat?, (← x.toInt?, ← y.toInt?, ← z.toInt?), ← parseRat d⟩
  | _ => none

/-- `x` is within a relative `1e-9` of `y` (squared lengths). -/
def closeSq (x y : Rat) : Bool := decide (absQ (x - y) ≤ (1 + absQ y) / 1000000000)

open Geom.Periodic in
def judgePeriodic (blk : List (List String)) : List String × Nat × Nat := Id.run do
  let id := match blk.head? with
    | some ["case", id] => id
    | _ => "?"
  let bad := ([s!"BAD_INPUT {id}"], 0, 0)
  let mut matrix : Option Lattice := none
  let mut cutoff : Rat := 0
  let mut sites : Array V3 := #[]
  let mut found : Array NEntry := #[]
  let mut mins : Array NEntry := #[]
  for ws in blk.drop 1 do
    match ws with
    | "M" :: rest =>
      match rats rest with
      | some [a, b, c, d, e, f, g, h, i] =>
        matrix := some ⟨⟨a, b, c⟩, ⟨d, e, f⟩, ⟨g, h, i⟩⟩
      | _ => return bad
    | ["c", c] =>
      match parseRat c with
      | some c => cutoff := c
      | none => return bad
    | "s" :: rest =>
      match rats rest with
      | some [x, y, z] => sites := sites.push ⟨x, y, z⟩
      | _ => return bad
    | "r" :: rest =>
      match parseEntry rest with
      | some e => found := found.push e
      | none => return bad
    | "m" :: rest =>
      match parseEntry rest with
      | some e => mins := mins.push e
      | none => return bad
    | _ => return bad
  let some a := matrix | return bad
  let some b := recipOf a | return bad
  if !recipB a b || cutoff ≤ 0 then return bad
  let c2 := cutoff * cutoff
  let slack := c2 / 1000000000
  let zero : Int × Int × Int := (0, 0, 0)
  let mut out : List String := []
  let mut total := 0
  for i in [0:sites.size] do
    for j in [0:sites.size] do
      let raw := (sites[j]!).sub (sites[i]!)
      let some (lo, hi) := boxOf b (c2 + slack) raw | return bad
      let dist2 (n : Int × Int × Int) := V3.nsq (cart a (shift raw n))
      let rust := found.toList.filter fun e => e.i == i && e.j == j
      for n in images a raw (c2 - slack) lo hi do
        if i == j && n == zero then continue
        total := total + 1
        if !rust.any (·.n == n) then out := s!"MISSING {id} {i} {j} {n}" :: out
      for e in rust do
        if (i == j && e.n == zero) || dist2 e.n > c2 + slack then
          out := s!"EXTRA {id} {i} {j} {e.n}" :: out
        if !closeSq (e.d * e.d) (dist2 e.n) then
          out := s!"WRONG_DISTANCE {id} {i} {j} {e.n}" :: out
      if (rust.map (·.n)).eraseDups.length != rust.length then
        out := s!"DUPLICATE {id} {i} {j}" :: out
      for e in mins.toList.filter fun e => e.i == i && e.j == j do
        if !closeSq (e.d * e.d) (dist2 e.n) then
          out := s!"MIN_WRONG_DISTANCE {id} {i} {j} {e.n}" :: out
        -- Every image at least as short as Rust's is in this box.
        let some (lo', hi') := boxOf b (dist2 e.n) raw | return bad
        if (images a raw (dist2 e.n) lo' hi').any
            (fun n => !closeSq (dist2 n) (dist2 e.n) && dist2 n < dist2 e.n) then
          out := s!"NOT_MINIMAL {id} {i} {j} {e.n}" :: out
  if found.any (fun e => e.i ≥ sites.size || e.j ≥ sites.size) then
    out := s!"EXTRA {id} unknown site" :: out
  return (out.reverse, total, mins.size)

def runPeriodic (lines : Array String) : IO UInt32 := do
  let mut bugs := 0
  let mut cases := 0
  let mut neighbors := 0
  let mut minima := 0
  let mut block : List (List String) := []
  for line in lines do
    let ws := words line
    if ws == ["end"] then
      cases := cases + 1
      let (verdicts, n, m) := judgePeriodic block.reverse
      neighbors := neighbors + n
      minima := minima + m
      for verdict in verdicts.take 20 do
        IO.println verdict
      bugs := bugs + verdicts.length
      block := []
    else
      block := ws :: block
  IO.println s!"periodic_cases: {cases} exact_neighbors: {neighbors} minimum_images: {minima}"
  IO.println s!"BUGS: {bugs}"
  return if cases == 0 || bugs > 0 then 1 else 0

partial def readLines (stream : IO.FS.Stream) (acc : Array String) : IO (Array String) := do
  let line ← stream.getLine
  if line.isEmpty then return acc
  let t := line.trimAscii.toString
  readLines stream (if t.isEmpty then acc else acc.push t)

def main (args : List String) : IO UInt32 := do
  let lines ← readLines (← IO.getStdin) #[]
  match args with
  | ["rmsd"] => runRmsd lines
  | ["smooth"] => runSmooth lines
  | ["mmff"] => runMmff lines
  | ["angle"] => runAngle lines
  | ["chiral"] => runChiral lines
  | ["periodic"] => runPeriodic lines
  | _ => IO.eprintln "usage: geom-check rmsd|smooth|mmff|angle|chiral|periodic < cases"; return 2
