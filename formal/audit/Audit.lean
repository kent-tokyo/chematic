/-
Audit body, appended by `formal/audit.sh` after the imports of one project.
Reads `formal/catalog.json` and, for the project named by `AUDIT_PROJECT`:

* every catalogued theorem exists and is a theorem;
* every theorem declared in the project's modules (proofs and challenges)
  depends on no axiom outside `allowed_axioms` (so no `sorryAx`);
* the statement of every catalogued theorem, together with every project
  definition it mentions (transitively), hashes to the value recorded in
  `formal/<project>/statements.lock`. With `AUDIT_UPDATE=1` the lock is
  rewritten instead.
-/
open Lean Meta Elab Command

namespace FormalAudit

/-- Constants a statement depends on: definitions, inductives, constructors
and recursors from the project's modules, followed through definition
bodies. Theorem bodies are never followed (proofs may change freely). -/
partial def closure (env : Environment) (inProject : Name → Bool)
    (todo : List Name) (seen : NameSet := {}) : NameSet := Id.run do
  let mut seen := seen
  let mut todo := todo
  while true do
    match todo with
    | [] => break
    | n :: rest =>
      todo := rest
      if seen.contains n || !inProject n then continue
      seen := seen.insert n
      let some ci := env.find? n | continue
      let mut next := ci.type.getUsedConstants.toList
      match ci with
      | .defnInfo d => next := next ++ d.value.getUsedConstants.toList
      | .inductInfo i => next := next ++ i.ctors
      | .ctorInfo c => next := next ++ [c.induct]
      | _ => pure ()
      todo := next ++ todo
  return seen

def mix (h : UInt64) (s : String) : UInt64 := mixHash h (hash s)

/-- Hash of one constant's interface: its kind, type and, for definitions,
its value. Binder names do not count. -/
def constHash (ci : ConstantInfo) : UInt64 :=
  let base := mixHash (hash ci.name) ci.type.hash
  match ci with
  | .defnInfo d => mixHash (mix base "def") d.value.hash
  | .thmInfo _ => mix base "thm"
  | .inductInfo i => mix (mix base "ind") (toString i.ctors)
  | .ctorInfo c => mix (mix base "ctor") (toString c.cidx)
  | _ => mix base "other"

def hex (x : UInt64) : String :=
  let s := String.mk (Nat.toDigits 16 x.toNat)
  String.mk (List.replicate (16 - s.length) '0') ++ s

def run : CommandElabM Unit := do
  let env ← getEnv
  let project := (← IO.getEnv "AUDIT_PROJECT").getD ""
  let catalogPath := (← IO.getEnv "AUDIT_CATALOG").getD "formal/catalog.json"
  let lockPath := (← IO.getEnv "AUDIT_LOCK").getD s!"formal/{project}/statements.lock"
  let update := (← IO.getEnv "AUDIT_UPDATE") == some "1"
  let json ← IO.ofExcept (Json.parse (← IO.FS.readFile catalogPath))
  let allowed : List Name := (← IO.ofExcept (json.getObjValAs? (List String) "allowed_axioms")).map
    String.toName
  let entries ← IO.ofExcept (json.getObjValAs? (Array Json) "theorems")
  let roots : List Name := (← IO.ofExcept
    ((json.getObjValD "projects").getObjValD project |>.getObjValAs? (List String) "modules")).map
    String.toName
  let modIdx := fun (n : Name) => (env.getModuleIdxFor? n).map fun i => env.header.moduleNames[i.toNat]!
  let inProject := fun (n : Name) => match modIdx n with
    | some m => roots.any (·.isPrefixOf m)
    | none => false
  let mut errors : Array String := #[]
  -- 1. Axioms of every theorem in the project's modules.
  let mut checked := 0
  for (n, ci) in env.constants.map₁.toList do
    if let .thmInfo _ := ci then
      if inProject n then
        checked := checked + 1
        let axioms ← liftCoreM (collectAxioms n)
        for a in axioms do
          unless allowed.contains a do
            errors := errors.push s!"{n} depends on axiom {a}"
  -- 2. Catalogued theorems exist; hash their statements.
  let mut lines : Array String := #[]
  for e in entries do
    unless (e.getObjValAs? String "project").toOption == some project do continue
    let decl := (← IO.ofExcept (e.getObjValAs? String "declaration")).toName
    let some ci := env.find? decl
      | errors := errors.push s!"{decl}: not found"; continue
    unless ci matches .thmInfo _ do
      errors := errors.push s!"{decl}: not a theorem"
    let deps := closure env inProject ci.type.getUsedConstants.toList
    let sorted := deps.toList.map toString |>.toArray.qsort (· < ·)
    let mut h : UInt64 := ci.type.hash
    for d in sorted do
      if let some dc := env.find? d.toName then
        h := mixHash h (constHash dc)
    lines := lines.push s!"{decl} {hex h} {sorted.size}"
  let body := String.intercalate "\n" (lines.toList.map id) ++ "\n"
  let header := "# Statement hashes for formal/catalog.json (see formal/README.md).\n" ++
    "# <declaration> <hash of statement + project definitions it uses> <number of definitions>\n" ++
    "# Regenerate with: AUDIT_UPDATE=1 formal/audit.sh " ++ project ++ "\n"
  if update then
    IO.FS.writeFile lockPath (header ++ body)
    logInfo s!"wrote {lockPath}"
  else
    let old ← IO.FS.readFile lockPath
    let oldLines := old.splitOn "\n" |>.filter fun l => !l.isEmpty && !l.startsWith "#"
    let newLines := lines.toList
    for l in newLines do
      unless oldLines.contains l do
        let name := (l.splitOn " ").headD ""
        errors := errors.push s!"statement changed (or new): {l}; locked: {
          (oldLines.find? (·.startsWith (name ++ " "))).getD "none"}"
    for l in oldLines do
      let name := (l.splitOn " ").headD ""
      unless newLines.any (·.startsWith (name ++ " ")) do
        errors := errors.push s!"locked statement no longer catalogued: {name}"
  if errors.isEmpty then
    logInfo s!"audit {project}: {checked} theorems use only {allowed}; {lines.size} statements match {lockPath}"
  else
    throwError (String.intercalate "\n" errors.toList)

end FormalAudit

#eval FormalAudit.run
