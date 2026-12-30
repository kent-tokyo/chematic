#!/usr/bin/env bash
# Differential test: Rust 3D geometry (Kabsch RMSD, distance-geometry bound
# smoothing, MMFF94 term gradients, R/S and E/Z from coordinates, periodic
# neighbor search)
# against the proved Lean model. See README.md.
# GEOM_MUTANT=0 skips the final mutation checks (they rebuild crates 24 times).
# Needs `lake` (Lean 4, version in lean/lean-toolchain) and cargo on PATH.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
rmsd_cases="${GEOM_RMSD_CASES:-2000}"
smooth_cases="${GEOM_SMOOTH_CASES:-3000}"
mols="${GEOM_MOLECULES:-1500}"
periodic_cases="${GEOM_PERIODIC_CASES:-2000}"
chembl="$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi"
corpus="$(mktemp)"
trap 'rm -f "$corpus"' EXIT
head -n "$mols" "$chembl" > "$corpus"

(cd "$here/lean" && lake build)
(cd "$here/harness" && cargo build --release --quiet)
harness="$CARGO_TARGET_DIR/release/geom-diff-harness"
check="$here/lean/.lake/build/bin/geom-check"

status=0
for seed in 1 2; do
  echo "== rmsd: seed $seed ($rmsd_cases random, mirrored and planted clouds)"
  "$harness" rmsd "$seed" "$rmsd_cases" | "$check" rmsd || status=1
done
echo "== rmsd: two conformers of each ChEMBL molecule (first $mols lines, <= 40 atoms)"
"$harness" rmsd-smiles 40 "$corpus" | "$check" rmsd || status=1
for seed in 1 2; do
  echo "== smooth: seed $seed ($smooth_cases dyadic bounds matrices)"
  "$harness" smooth "$seed" "$smooth_cases" | "$check" smooth || status=1
done
echo "== mmff: bond, vdW and electrostatic energy and gradient (first $mols lines, <= 30 heavy atoms)"
"$harness" mmff-smiles 30 "$corpus" | "$check" mmff || status=1
echo "== angle: angle, stretch-bend, out-of-plane and torsion terms (first $mols lines, <= 30 heavy atoms)"
"$harness" angle-smiles 30 "$corpus" | "$check" angle || status=1
echo "== chiral: R/S and E/Z after exact rotations and mirror images (first $mols lines)"
"$harness" chiral-smiles 40 "$corpus" | "$check" chiral || status=1
for seed in 1 2; do
  echo "== periodic: seed $seed ($periodic_cases random lattices: neighbor lists and minimum images)"
  "$harness" periodic "$seed" "$periodic_cases" | "$check" periodic || status=1
done
if [ "${GEOM_MUTANT:-1}" != 0 ]; then
  for m in rmsd smooth mmff angles chiral periodic; do
    echo "== $m: mutation check"
    "$here/mutate-$m.sh" || status=1
  done
  # The mutation checks leave a mutant harness binary behind; rebuild it.
  (cd "$here/harness" && cargo build --release --quiet)
fi
exit "$status"
