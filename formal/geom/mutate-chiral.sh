#!/usr/bin/env bash
# Mutation check for `geom-check chiral`: three planted bugs in
# `assign_stereo_from_3d` (crates/chematic-3d/src/stereo3d.rs), each of which
# must be caught.
#   vol-sign:      one cofactor of the signed volume has the wrong sign (the
#                  result is no longer a determinant, so rotations change R/S);
#   vol-origin:    the first edge is measured from the origin, not from p4
#                  (translations change R/S);
#   dihedral-axis: the bond axis b2 is the position of a2, not a2 − a1
#                  (translations change E/Z).
# The source file is restored on exit; the script refuses to run if it has
# local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-3d/src/stereo3d.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT
corpus="$(mktemp)"
head -n 400 "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" > "$corpus"

status=0
for mutant in vol-sign vol-origin dihedral-axis; do
  cp "$backup" "$src"
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1:3]
if mutant == "vol-sign":
    old = "ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx)"
    new = "ax * (by * cz - bz * cy) + ay * (bx * cz - bz * cx)"
elif mutant == "vol-origin":
    old = "    let ax = p1.x - p4.x;\n"
    new = "    let ax = p1.x;\n"
else:
    old = "    let b2 = pa2.sub(&pa1);\n"
    new = "    let b2 = pa2;\n"
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/geom-diff-harness" chiral-smiles 40 "$corpus" \
    | "$here/lean/.lake/build/bin/geom-check" chiral || true)"
  echo "$out" | tail -1
  if grep -q "^\(RS_NOT_KEPT\|RS_NOT_SWAPPED\|EZ_CHANGED\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
rm -f "$corpus"
exit "$status"
