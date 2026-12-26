#!/usr/bin/env bash
# Differential test: record bounds, checkpoints and resumed runs of the Rust
# `SdfValidator` and the SDF molecule readers vs. the Lean model the proofs are about.
# SDF_MUTANT=0 skips the final mutation check (it rebuilds chematic-mol).
# Needs `lake` (Lean 4, version in lean/lean-toolchain) and cargo on PATH.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"

(cd "$here/lean" && lake build)
(cd "$here/harness" && cargo build --release --quiet)
harness="$CARGO_TARGET_DIR/release/sdf-diff-harness"
check="$here/lean/.lake/build/bin/sdf-check"

status=0
for seed in 1 2 3; do
  echo "== seed $seed (50000 inputs)"
  "$harness" "$seed" 50000 | "$check" || status=1
done
if [ "${SDF_MUTANT:-1}" != 0 ]; then
  echo "== mutation check (seven wrong splitting / checkpoint steps)"
  "$here/mutate.sh" || status=1
fi
exit "$status"
