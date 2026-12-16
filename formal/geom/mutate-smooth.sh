#!/usr/bin/env bash
# Mutation check for `geom-check smooth`: three planted bugs in
# `triangle_smooth_bounds` (crates/chematic-3d/src/rdkit_embed/dg.rs), each
# of which must be caught.
#   upper:     the upper bound through k is u(i,k) - u(k,j) (cuts off real
#              geometries: WITNESS_EXCLUDED);
#   lower:     the lower bound through k is l(i,k) + u(k,j);
#   no-fail:   inconsistent bounds are not reported (REPLAY_MISMATCH).
# The source file is restored on exit; the script refuses to run if it has
# local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-3d/src/rdkit_embed/dg.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

status=0
for mutant in upper lower no-fail; do
  cp "$backup" "$src"
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1:3]
if mutant == "upper":
    old = "                let sum_uik_ukj = uik + ukj;\n"
    new = "                let sum_uik_ukj = uik - ukj; // MUTANT\n"
elif mutant == "lower":
    old = "                let diff_lik_ujk = lik - ukj;\n"
    new = "                let diff_lik_ujk = lik + ukj; // MUTANT\n"
else:
    old = "                } else if l_bound - u_bound > 0.0 {\n                    return false;\n"
    new = "                } else if l_bound - u_bound > 0.0 {\n                    continue; // MUTANT\n"
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/geom-diff-harness" smooth 1 1000 \
    | "$here/lean/.lake/build/bin/geom-check" smooth || true)"
  echo "$out" | tail -1
  if grep -q "^\(REPLAY_MISMATCH\|WITNESS_EXCLUDED\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
    echo "  witness-excluded verdicts: $(grep -c "^WITNESS_EXCLUDED " <<<"$out" || true)"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
