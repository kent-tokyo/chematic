#!/usr/bin/env bash
# Mutation check for the MCS branching and bounds (`Prune.lean`,
# `Maximum.bondOptimum`): three planted bugs in crates/chematic-smarts/src/mcs.rs,
# each of which `graph-check mcs` on the exact cases must catch.
#   frontier: the atom objective excludes the frontier atom unconditionally
#             (the #1371 bug: extensions reaching it later are lost);
#   bond-atom: the bond objective also excludes the frontier atom;
#   bond-bound: the bond-count bound prunes a branch that could beat the
#             best result by one bond.
# The source file is restored on exit; the script refuses to run if it has
# local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-smarts/src/mcs.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

status=0
for mutant in frontier bond-atom bond-bound; do
  cp "$backup" "$src"
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1:3]
if mutant == "frontier":
    old = "                if state.mols[0].neighbors(frontier).all(|(neighbor, bond)| {\n"
    new = "                if true || state.mols[0].neighbors(frontier).all(|(neighbor, bond)| { // MUTANT\n"
elif mutant == "bond-atom":
    old = """    if let Some(bonds) = &mut state.bond_bound {
        for (neighbor, bond) in state.mols[0].neighbors(frontier) {
            if mapping.is_mapped(0, neighbor) && bonds.is_allowed(bond) {"""
    new = """    // MUTANT: also exclude the frontier atom.
    state.atom_bound.set_excluded(frontier, true);
    state.undo_atoms.push(frontier);
""" + old
else:
    old = "                return atoms >= self.config.min_atoms && bonds > self.best.bond_count;\n"
    new = "                return atoms >= self.config.min_atoms && bonds > self.best.bond_count + 1; // MUTANT\n"
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" mcs-exact 1 2000 \
    | "$here/lean/.lake/build/bin/graph-check" mcs || true)"
  echo "$out" | tail -1
  if grep -q "^\(NON_OPTIMAL\|NON_OPTIMAL_BONDS\|UNDERSIZED\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
