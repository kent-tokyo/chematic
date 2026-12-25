import Fp.Exact
import Fp.Delta

/-!
`fp-check float-facts [N]`: checks the two properties `Fp.Rounding` assumes
of IEEE 754 division on Lean's `Float` (binary64), for every fraction in
`[0, 1]` with denominator at most `N` (default 4096, the largest union Rust
divides by): walking the Farey sequence in increasing order, the rounded
quotients and their bit patterns never decrease, and every fraction below 1
rounds below `1.0`.

`fp-check search`: reads the harness output on stdin and recomputes every
search by scoring all database fingerprints with the same f64 formula, then
ranking by score descending and index ascending. Any difference is reported
as `FALSE_NEGATIVE` (a hit Rust dropped), `FALSE_POSITIVE` (a hit Rust
should not return) or `MISMATCH` (same hits, different order or score bits).

`fp-check delta`: reads `fp-diff-harness delta` output and compares every
`write_delta` / `apply_delta` with the model in `Fp/Delta.lean`.
-/

def popcount64 (x : UInt64) : Nat :=
  let m1 : UInt64 := 0x5555555555555555
  let m2 : UInt64 := 0x3333333333333333
  let m4 : UInt64 := 0x0f0f0f0f0f0f0f0f
  let h : UInt64 := 0x0101010101010101
  let x : UInt64 := x - ((x >>> 1) &&& m1)
  let x : UInt64 := (x &&& m2) + ((x >>> 2) &&& m2)
  let x : UInt64 := (x + (x >>> 4)) &&& m4
  ((x * h) >>> 56).toNat

def hexDigit (c : Char) : Nat :=
  if c.isDigit then c.toNat - '0'.toNat else c.toNat - 'a'.toNat + 10

def parseHex (s : String) : Nat := s.foldl (fun acc c => acc * 16 + hexDigit c) 0

/-- 512 hex digits = 256 little-endian bytes = 32 little-endian words. -/
def parseFp (s : String) : Array UInt64 := Id.run do
  let cs := s.toList.toArray
  let mut words := Array.mkEmpty 32
  for w in [0:32] do
    let mut x : UInt64 := 0
    for b in [0:8] do
      let j := 2 * (8 * w + b)
      let byte := hexDigit cs[j]! * 16 + hexDigit cs[j + 1]!
      x := x ||| (UInt64.ofNat byte <<< UInt64.ofNat (8 * b))
    words := words.push x
  return words

def pop (a : Array UInt64) : Nat := a.foldl (fun n x => n + popcount64 x) 0

def inter (a b : Array UInt64) : Nat := Id.run do
  let mut n := 0
  for i in [0:32] do
    n := n + popcount64 (a[i]! &&& b[i]!)
  return n

/-- Rust `tanimoto_with_counts_f64` / `popcount_tanimoto`. -/
def score (i q p : Nat) : Float :=
  let u := q + p - i
  if u == 0 then 1.0 else Float.ofNat i / Float.ofNat u

/-- Rust `compare_rank`: score descending, then index ascending. -/
def before (x y : Nat × Float) : Bool := y.2 < x.2 || (x.2 == y.2 && x.1 < y.1)

def floatFacts (n : Nat) : IO UInt32 := do
  -- Farey sequence of order n: a/b, c/d consecutive.
  let mut a := 0; let mut b := 1; let mut c := 1; let mut d := n
  let mut prev : Float := 0.0
  let mut count := 1
  let mut bad := 0
  while c ≤ n do
    let v := Float.ofNat c / Float.ofNat d
    if v < prev || v.toBits < prev.toBits then
      bad := bad + 1
      if bad ≤ 10 then IO.println s!"NOT_MONOTONE {a}/{b} -> {c}/{d}"
    if c < d && !(v < 1.0) then
      bad := bad + 1
      if bad ≤ 10 then IO.println s!"NOT_BELOW_ONE {c}/{d}"
    prev := v
    count := count + 1
    let k := (n + b) / d
    let e := k * c - a
    let f := k * d - b
    a := c; b := d; c := e; d := f
    if a == 1 && b == 1 then break
  IO.println s!"float-facts: {count} fractions with denominator <= {n}, {bad} failures"
  return if bad == 0 then 0 else 1

structure Stats where
  searches : Nat := 0
  pairs : Nat := 0
  hits : Nat := 0
  bad : Nat := 0

def judge (stats : Stats) (ranked : Array (Nat × Float)) (label : String) (t : Float) (k : Nat)
    (rust : Array (Nat × UInt64)) : IO Stats := do
  let expected := (ranked.toList.takeWhile (fun h => t ≤ h.2) |>.take k).toArray
  let mut stats := { stats with searches := stats.searches + 1, hits := stats.hits + rust.size }
  let same := expected.size == rust.size &&
    (expected.zip rust).all fun (e, r) => e.1 == r.1 && e.2.toBits == r.2
  unless same do
    stats := { stats with bad := stats.bad + 1 }
    if stats.bad ≤ 20 then
      let eIdx := expected.map (·.1)
      let rIdx := rust.map (·.1)
      let kind := if eIdx.any (!rIdx.contains ·) then "FALSE_NEGATIVE"
        else if rIdx.any (!eIdx.contains ·) then "FALSE_POSITIVE" else "MISMATCH"
      IO.println s!"{kind} {label} threshold={t} k={k} expected={eIdx.toList.take 8} rust={rIdx.toList.take 8}"
  return stats

partial def search : IO UInt32 := do
  let stdin ← IO.getStdin
  let mut db : Array (Array UInt64) := #[]
  let mut pops : Array Nat := #[]
  let mut ranked : Array (Nat × Float) := #[]
  let mut stats : Stats := {}
  let mut pending : Option (String × Float × Nat × Nat × Array (Nat × UInt64)) := none
  repeat
    let line ← stdin.getLine
    if line.isEmpty then break
    let parts := (line.replace "\n" "").splitOn " "
    match parts with
    | ["D", h] =>
      let fp := parseFp h
      db := db.push fp; pops := pops.push (pop fp)
    | ["Q", h] =>
      let q := parseFp h
      let qp := pop q
      let scores := (db.zip pops).mapIdx fun i (fp, p) => (i, score (inter q fp) qp p)
      ranked := scores.qsort before
      stats := { stats with pairs := stats.pairs + db.size }
    | ["S", label, t, k, n] =>
      pending := some (label, Float.ofBits (UInt64.ofNat (parseHex t)), k.toNat!, n.toNat!, #[])
    | ["H", i, s] =>
      if let some (label, t, k, n, hits) := pending then
        pending := some (label, t, k, n, hits.push (i.toNat!, UInt64.ofNat (parseHex s)))
    | _ => throw (IO.userError s!"bad line: {line}")
    if let some (label, t, k, n, hits) := pending then
      if hits.size == n then
        stats ← judge stats ranked label t k hits
        pending := none
  IO.println s!"search: {stats.searches} searches, {db.size} fingerprints, {stats.pairs} query/fingerprint pairs, {stats.hits} hits, {stats.bad} wrong"
  return if stats.bad == 0 && stats.searches > 0 then 0 else 1

section Delta
open Fp.Delta

def parseList {β : Type} (f : String → β) (s : String) : List β :=
  if s == "-" then [] else (s.splitOn ",").map f

def parseSlot (s : String) : Slot Nat :=
  match s.splitOn ":" with
  | [i, l, f] => ⟨i.toNat!, l == "1", f.toNat!⟩
  | _ => panic! s!"bad slot {s}"

def parseIndex (next slots : String) : Index Nat := ⟨parseList parseSlot slots, next.toNat!⟩

def parseDelta (next del pr add : String) : Delta Nat :=
  ⟨next.toNat!, parseList String.toNat! del, parseList String.toNat! pr, parseList parseSlot add⟩

def wfB (i : Index Nat) : Bool :=
  decide (i.slots.Pairwise (fun x y => x.id < y.id)) && i.slots.all (fun s => s.id < i.next)

structure DeltaStats where
  cases : Nat := 0
  written : Nat := 0
  refused : Nat := 0
  tampered : Nat := 0
  accepted : Nat := 0
  bad : Nat := 0

/-- Judges the harness output of `fp-diff-harness delta` against the model. -/
partial def delta : IO UInt32 := do
  let stdin ← IO.getStdin
  let mut base : Index Nat := ⟨[], 0⟩
  let mut target : Index Nat := ⟨[], 0⟩
  let mut current : Option (Delta Nat) := none
  let mut tampered := false
  let mut stats : DeltaStats := {}
  let mut report := fun (s : DeltaStats) (kind : String) => do
    if s.bad < 20 then IO.println s!"{kind} case={s.cases}"
    return { s with bad := s.bad + 1 }
  repeat
    let line ← stdin.getLine
    if line.isEmpty then break
    match (line.replace "\n" "").splitOn " " with
    | ["B", n, s] =>
      base := parseIndex n s
      stats := { stats with cases := stats.cases + 1 }
      unless wfB base do stats ← report stats "BASE_NOT_WF"
    | ["T", n, s] =>
      target := parseIndex n s
      unless wfB target do stats ← report stats "TARGET_NOT_WF"
    | ["D", "err"] =>
      stats := { stats with refused := stats.refused + 1 }
      if (diff base target).isSome then stats ← report stats "DIFF_RUST_REFUSED"
    | ["D", n, d, p, a] =>
      let rust := parseDelta n d p a
      current := some rust
      tampered := false
      stats := { stats with written := stats.written + 1 }
      match diff base target with
      | none => stats ← report stats "DIFF_RUST_ACCEPTED"
      | some m => unless m = rust do stats ← report stats "DIFF_MISMATCH"
    | ["M", n, d, p, a] =>
      current := some (parseDelta n d p a)
      tampered := true
      stats := { stats with tampered := stats.tampered + 1 }
    | "R" :: rest =>
      let some d := current | throw (IO.userError "R without a delta")
      let model := apply base d
      match rest with
      | ["err"] =>
        if model.isSome then stats ← report stats "APPLY_RUST_REFUSED"
      | [n, s] =>
        let rust := parseIndex n s
        if tampered then stats := { stats with accepted := stats.accepted + 1 }
        unless wfB rust do stats ← report stats "RESULT_NOT_WF"
        match model with
        | none => stats ← report stats "APPLY_RUST_ACCEPTED"
        | some m => unless m = rust do stats ← report stats "APPLY_MISMATCH"
        unless tampered do
          unless rust = target do stats ← report stats "REPLAY_NOT_TARGET"
      | _ => throw (IO.userError s!"bad line: {line}")
    | ["S", flag] =>
      unless flag == "1" do stats ← report stats "RESTORED_DIFFERS"
    | _ => throw (IO.userError s!"bad line: {line}")
  IO.println s!"delta: {stats.cases} cases, {stats.written} written, {stats.refused} refused, {stats.tampered} tampered ({stats.accepted} accepted), {stats.bad} wrong"
  return if stats.bad == 0 && stats.written > 0 && stats.refused > 0 && stats.accepted > 0 then 0 else 1

end Delta

def main (args : List String) : IO UInt32 := do
  match args with
  | ["float-facts"] => floatFacts 4096
  | ["float-facts", n] => floatFacts n.toNat!
  | ["search"] => search
  | ["delta"] => delta
  | _ =>
    IO.println "usage: fp-check float-facts [N] | search | delta"
    return 2
