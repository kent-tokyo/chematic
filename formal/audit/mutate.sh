#!/usr/bin/env bash
# Mutation check for the formal audit: each mutant must be caught.
#   1. a main theorem weakened (`↔` to `→`)    -> Challenges.Check fails to build
#   2. a supporting theorem weakened (`↔` to `→`) -> statement hash differs from the lock
#   3. a theorem proved with `sorry`            -> audit reports sorryAx
#   4. a theorem using a new axiom              -> audit reports the axiom
# Lean files are restored on exit; refuses to run if they have local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
lean="$root/formal/graph/lean"
ring="$lean/Graph/Ring.lean"
threshold="$lean/Graph/Threshold.lean"
for f in "$ring" "$threshold"; do
  git -C "$root" diff --quiet -- "$f" || { echo "refusing: $f has local edits" >&2; exit 2; }
done
backup="$(mktemp -d)"
cp "$ring" "$threshold" "$backup/"
restore() { cp "$backup/Ring.lean" "$ring"; cp "$backup/Threshold.lean" "$threshold"; }
trap 'restore; rm -rf "$backup"; (cd "$lean" && lake build >/dev/null 2>&1 || true)' EXIT

audit() { "$root/formal/audit.sh" graph 2>&1 || true; }
expect() { # name, pattern, output
  if grep -q -- "$2" <<<"$3"; then echo "mutant killed: $1"; else
    echo "$3" | tail -20; echo "mutant survived: $1 (no '$2')" >&2; exit 1; fi
}

python3 - "$ring" <<'PY'
import sys
p = sys.argv[1]; t = open(p).read()
t = t.replace("theorem onCycle_iff ", "theorem onCycle_iff_orig ", 1)
t = t.replace("end Graph.Ring", """theorem onCycle_iff (n : Nat) (bonds : List (Nat × Nat)) (v : Nat) :
    onCycle n bonds v = true → OnCycle n bonds v :=
  (onCycle_iff_orig n bonds v).mp

end Graph.Ring""")
open(p, "w").write(t)
PY
out="$(cd "$lean" && lake build 2>&1 || true)"
expect "main theorem weakened" "Challenges/Check.lean.*Type mismatch" "$out"
restore

python3 - "$threshold" <<'PY'
import sys
p = sys.argv[1]; t = open(p).read()
old = "rankSize a b ≤ rankSize c d ↔ a < c ∨ (a = c ∧ b ≤ d)"
assert t.count(old) == 1
open(p, "w").write(t.replace(old, "rankSize a b ≤ rankSize c d → a < c ∨ (a = c ∧ b ≤ d)"))
PY
expect "supporting theorem weakened" "statement changed (or new): Graph.Threshold.rankSize_le_iff" "$(audit)"
restore

printf '\ntheorem audit_mutant_sorry : 1 = 2 := by sorry\n' >> "$threshold"
expect "sorry" "audit_mutant_sorry depends on axiom sorryAx" "$(audit)"
restore

printf '\naxiom audit_mutant_axiom : False\ntheorem audit_mutant_false : 1 = 2 := audit_mutant_axiom.elim\n' >> "$threshold"
expect "extra axiom" "audit_mutant_false depends on axiom Graph.Threshold.audit_mutant_axiom\|audit_mutant_false depends on axiom audit_mutant_axiom" "$(audit)"
