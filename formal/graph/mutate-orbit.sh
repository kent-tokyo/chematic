#!/usr/bin/env bash
# Mutation check for `graph-check orbit`: two planted bugs in the pruned
# canonical search (crates/chematic-smiles/src/canonical_search.rs), each of
# which must be caught (ORBIT_MISMATCH).
#   one-orbit: every target cell is treated as one automorphism orbit;
#   unverified: the swap of all two-atom cells prunes without being checked
#               against the graph.
# The source file is restored on exit; the script refuses to run if it has
# local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-smiles/src/canonical_search.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

status=0
for mutant in one-orbit unverified; do
  cp "$backup" "$src"
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1:3]
if mutant == "one-orbit":
    old = "            let representatives = if members[1..].iter().all(|&other| {\n"
    new = "            let representatives = if true || members[1..].iter().all(|&other| { // MUTANT\n"
else:
    old = "    image[members[0]] == members[1] as u32 && verify_full_bijection(graph, &image)\n"
    new = "    image[members[0]] == members[1] as u32 // MUTANT\n"
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet 2>/dev/null)
  out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" orbit 1 3000 \
    | "$here/lean/.lake/build/bin/graph-check" orbit || true)"
  echo "$out" | tail -1
  if grep -q "^ORBIT_MISMATCH " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
