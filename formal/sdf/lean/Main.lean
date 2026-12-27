import Sdf

/-!
`sdf-check`: judge the harness's lines against the model. Each input line is
`lines|records|checkpoints|resumes|readers`:

* `lines`: the input, one `<kind><bytes>` per line (`T` terminator, `B` blank,
  `O` other), comma separated;
* `records`: `index:byte_offset:first_line:bytes` of each yielded record;
* `checkpoints`: `next_index:byte_offset:line` after each record;
* `resumes`: the records of a run resumed at each checkpoint, `;` separated;
* `readers`: `framed/by_line/ranges/record_reader/reader` of the molecule
  readers (see `readers` in the harness).
-/

structure Line where
  kind : Char
  bytes : Nat

def split (s : String) (sep : String) : List String :=
  if s.isEmpty then [] else (s.splitOn sep)

def parseLine (s : String) : Line :=
  { kind := s.front, bytes := (s.drop 1).toString.toNat! }

def size (ls : List Line) : Nat := (ls.map Line.bytes).sum

def model (input : List Line) : List (List Line) :=
  Sdf.records (·.kind == 'T') (·.kind == 'B') input

/-- The records as the validator reports them, numbered from `index`. -/
def report (index offset count : Nat) : List (List Line) → List String
  | [] => []
  | r :: rs =>
    s!"{index}:{offset}:{count + 1}:{size r}" ::
      report (index + 1) (offset + size r) (count + r.length) rs

/-- The blocks the molecule readers keep, as `(offset, text size)`. -/
def modelReader (offset : Nat) : List (List Line) → List (Nat × Nat)
  | [] => []
  | b :: bs =>
    let text := Sdf.body (·.kind == 'T') b
    let rest := modelReader (offset + size b) bs
    if text.all (·.kind == 'B') then rest else (offset, size text) :: rest

def readerReport (input : List Line) : String :=
  let kept := modelReader 0 (Sdf.blocks (·.kind == 'T') input)
  let sizes := ",".intercalate (kept.map fun p => s!"{p.2}")
  let ranges := ",".intercalate (kept.map fun p => s!"{p.1}:{p.2}")
  s!"{sizes}/{sizes}/{ranges}/{kept.length}/{kept.length}"

def verdict (line : String) : String :=
  match line.splitOn "|" with
  | [input, recs, cks, resumes, readers] =>
    let input := (split input ",").map parseLine
    let expected := model input
    let n := expected.length
    let full := report 0 0 0 expected
    if readers != readerReport input then
      s!"reader-mismatch expected {readerReport input}"
    else if split recs "," != full then
      s!"records-mismatch expected {full}"
    else
      let checkpoint (k : Nat) :=
        let done := (expected.take k).flatten
        s!"{k}:{size done}:{done.length + 1}"
      let ks := (List.range n).map (· + 1)
      if split cks "," != ks.map checkpoint then
        s!"checkpoint-mismatch expected {ks.map checkpoint}"
      else
        let rest (k : Nat) := ",".intercalate (full.drop k)
        let got := if n == 0 then [] else resumes.splitOn ";"
        if got != ks.map rest then
          s!"resume-mismatch expected {ks.map rest}"
        else "ok"
  | _ => "bad-line"

partial def loop (stdin : IO.FS.Stream) (cases wrong : Nat) : IO UInt32 := do
  let line ← stdin.getLine
  if line.isEmpty then
    IO.println s!"sdf: {cases} cases, {wrong} wrong"
    return if wrong == 0 && cases > 0 then 0 else 1
  let v := verdict (line.dropEndWhile Char.isWhitespace).toString
  if v != "ok" && wrong < 5 then
    IO.println s!"{(v.splitOn " ").head!} case {cases}: {v}\n  {line}"
  loop stdin (cases + 1) (if v == "ok" then wrong else wrong + 1)

def main : IO UInt32 := do loop (← IO.getStdin) 0 0
