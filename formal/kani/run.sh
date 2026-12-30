#!/usr/bin/env bash
# Verify bitvec.rs with Kani, then check that planted bugs are caught.
# KANI_MUTANT=0 skips the planted bugs. See README.md for the setup.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
want="$(cat "$here/KANI_VERSION")"
have="$(cargo kani --version | sed -n 's/^Kani Rust Verifier \([^ ]*\).*/\1/p')"
[ "$have" = "$want" ] || { echo "need Kani $want, found '${have:-none}'" >&2; exit 1; }
command -v z3 >/dev/null || { echo "z3 is not on PATH" >&2; exit 1; }

echo "== proofs about crates/chematic-fp/src/bitvec.rs"
(cd "$here" && cargo kani --jobs "${KANI_JOBS:-3}" --output-format terse)

if [ "${KANI_MUTANT:-1}" != 0 ]; then
  echo "== planted bugs"
  python3 "$here/mutate.py"
fi
