#!/usr/bin/env bash
# Mutation check for `graph-check canon`: two planted bugs in canonical
# SMILES (crates/chematic-smiles/src/canonical/), each of which must be caught.
#   morgan: write from plain Morgan ranks, skipping the individualize-refine
#           search, so ties are broken by input atom order (NOT_INVARIANT);
#   charge: a +1 charge is not written (both bracket-atom writers) (the string parses back to another
#           molecule: NOT_ISO).
# The source files are restored on exit; the script refuses to run if they
# have local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
core="$root/crates/chematic-smiles/src/canonical/core.rs"
writer="$root/crates/chematic-smiles/src/canonical/writer.rs"
git -C "$root" diff --quiet -- "$core" "$writer" || { echo "refusing: canonical sources have local edits" >&2; exit 2; }
backup="$(mktemp -d)"
cp "$core" "$backup/core.rs"
cp "$writer" "$backup/writer.rs"
trap 'cp "$backup/core.rs" "$core"; cp "$backup/writer.rs" "$writer"; rm -rf "$backup"' EXIT

status=0
for mutant in morgan charge; do
  cp "$backup/core.rs" "$core"
  cp "$backup/writer.rs" "$writer"
  python3 - "$core" "$writer" "$mutant" <<'PY'
import sys
core, writer, mutant = sys.argv[1:4]
if mutant == "morgan":
    path = core
    old = "fn winning_individualized_ranks_single(mol: &Molecule) -> (Vec<u64>, String) {\n"
    new = old + """    if true {
        // MUTANT: plain Morgan ranks, ties left to input order.
        let ranks = morgan_ranks(mol);
        let (s, _) = CanonicalWriter::new(mol, &ranks).write_all_with_order();
        return (ranks, s);
    }
"""
else:
    path = writer
    old = "                1 => self.out.push('+'),\n"
    new = "                1 => {} // MUTANT\n"
text = open(path).read()
assert text.count(old) >= 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" canon 1 500 \
    | "$here/lean/.lake/build/bin/graph-check" canon || true)"
  echo "$out" | tail -1
  if grep -q "^\(NOT_INVARIANT\|NOT_ISO_G_TO_P\|NOT_ISO_P_TO_G\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
