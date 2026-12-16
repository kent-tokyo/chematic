#!/usr/bin/env bash
# Differential test: Rust fingerprint threshold / top-k search vs. full
# scoring in Lean, plus the floating-point facts the proofs assume.
# FP_MUTANT=0 skips the final mutation check (it rebuilds chematic-fp 5 times).
# Needs `lake` (Lean 4, version in lean/lean-toolchain) and cargo on PATH.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
db="${FP_DB:-5000}"
queries="${FP_QUERIES:-256}"

(cd "$here/lean" && lake build)
(cd "$here/harness" && cargo build --release --quiet)
harness="$CARGO_TARGET_DIR/release/fp-diff-harness"
check="$here/lean/.lake/build/bin/fp-check"

status=0
echo "== float-facts: IEEE division is monotone and stays below 1.0 (denominators <= 4096)"
"$check" float-facts 4096 || status=1
for seed in 1 2 3; do
  echo "== search: seed $seed ($db fingerprints x $queries queries)"
  "$harness" search "$seed" "$db" "$queries" | "$check" search || status=1
done
echo "== search: exhaustive 8-bit fingerprints across four fold blocks"
"$harness" small | "$check" search || status=1
if [ "${FP_MUTANT:-1}" != 0 ]; then
  echo "== search: mutation check (five wrong pruning / ranking steps)"
  "$here/mutate-search.sh" || status=1
fi
exit "$status"
