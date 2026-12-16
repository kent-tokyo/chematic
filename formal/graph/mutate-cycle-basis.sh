#!/usr/bin/env bash
# Mutation check for `graph-check cycle-basis`: two planted bugs in the SSSR
# selection and output (crates/chematic-perception/src/sssr/basis.rs), each of which
# must be caught by the cycle-basis certificate check.
#   dependent: a candidate whose lowest bond is already a pivot is accepted
#              without reduction (the set can contain a dependent ring);
#   early:     the selection stops one ring short of the cycle rank;
#   order:     atoms 1 and 2 of every ring of four or more atoms are swapped
#              (the atom list no longer walks the ring).
# The source file is restored on exit; the script refuses to run if it has
# local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-perception/src/sssr/basis.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

status=0
for mutant in dependent early order; do
  cp "$backup" "$src"
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1], sys.argv[2]
text = open(path).read()
if mutant == "dependent":
    old = """            return true;
        }
        row ^= bit_basis[pivot];"""
    new = """            return true;
        }
        return true; // MUTANT"""
elif mutant == "early":
    old = "if selected_atoms.len() == r {"
    new = "if selected_atoms.len() + 1 == r { // MUTANT"
else:
    old = "    selected_atoms.sort_by_key(|ring| ring.len());"
    new = old + """
    for ring in selected_atoms.iter_mut().filter(|ring| ring.len() >= 4) {
        ring.swap(1, 2); // MUTANT
    }"""
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" cycle-basis 1 2000 \
    | "$here/lean/.lake/build/bin/graph-check" cycle-basis || true)"
  echo "$out" | tail -2
  if grep -q "^NOT_[A-Z_]* [^ ]*/sssr" <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
