#!/usr/bin/env bash
# Mutation check for `geom-check rmsd`: four planted bugs in the Kabsch
# superposition (crates/chematic-3d/src/align.rs), each of which must be
# caught.
#   smallest:    the eigenvector of the smallest eigenvalue is used (a proper
#                rotation, but not the best one: NOT_OPTIMAL);
#   inverse:     the returned rotation is the inverse of the optimal one;
#   translation: the translation adds the rotated mobile centroid instead of
#                subtracting it (the reported RMSD is not achieved);
#   sweeps:      one Jacobi sweep instead of up to 100 (unconverged).
# The source file is restored on exit; the script refuses to run if it has
# local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-3d/src/align.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

status=0
for mutant in smallest inverse translation sweeps; do
  cp "$backup" "$src"
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1:3]
if mutant == "smallest":
    old = "    let best = (0..4).max_by(|&i, &j| a[i][i].total_cmp(&a[j][j])).unwrap();\n"
    new = "    let best = (0..4).min_by(|&i, &j| a[i][i].total_cmp(&a[j][j])).unwrap(); // MUTANT\n"
elif mutant == "inverse":
    old = "    let [w, x, y, z] = std::array::from_fn(|i| v[i][best]);\n"
    new = old + "    let w = -w; // MUTANT\n"
elif mutant == "translation":
    old = "        reference_centroid[axis]\n            - (0..3)\n"
    new = "        reference_centroid[axis]\n            + (0..3) // MUTANT\n"
else:
    old = "    for _ in 0..100 {\n"
    new = "    for _ in 0..1 { // MUTANT\n"
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/geom-diff-harness" rmsd 1 500 \
    | "$here/lean/.lake/build/bin/geom-check" rmsd || true)"
  echo "$out" | tail -1
  if grep -q "^\(NOT_PROPER\|NOT_ACHIEVED\|NOT_OPTIMAL\|NOT_INVARIANT\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
