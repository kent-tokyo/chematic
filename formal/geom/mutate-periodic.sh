#!/usr/bin/env bash
# Mutation check for `geom-check periodic`: five planted bugs in
# chematic-crystal's periodic search, each of which must be caught.
#   range:     the image box ignores the cutoff (MISSING / NOT_MINIMAL);
#   rounded:   `minimum_image` keeps the per-axis round() candidate only;
#   scan:      the cell list scans only the center's own bin along x;
#   reach:     bins next to the outermost centers are not built;
#   shift:     the cell list's shared image range ignores the cutoff.
# The source files are restored on exit; the script refuses to run if they
# have local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
periodic="$root/crates/chematic-crystal/src/periodic.rs"
neighbor="$root/crates/chematic-crystal/src/neighbor.rs"
git -C "$root" diff --quiet -- "$periodic" "$neighbor" || { echo "refusing: crystal sources have local edits" >&2; exit 2; }
backup="$(mktemp -d)"
cp "$periodic" "$backup/periodic.rs"
cp "$neighbor" "$backup/neighbor.rs"
trap 'cp "$backup/periodic.rs" "$periodic"; cp "$backup/neighbor.rs" "$neighbor"; rm -rf "$backup"' EXIT

status=0
for mutant in range rounded scan reach shift; do
  cp "$backup/periodic.rs" "$periodic"
  cp "$backup/neighbor.rs" "$neighbor"
  python3 - "$periodic" "$neighbor" "$mutant" <<'PY'
import sys
periodic, neighbor, mutant = sys.argv[1:4]
path, old, new = {
    "range": (periodic, "    let half = bound * reciprocal_row_norm;\n",
              "    let half = 0.0 * bound * reciprocal_row_norm; // MUTANT\n"),
    "rounded": (periodic, "        ranges[axis] = padded_axis_range(lo, hi);\n",
                "        ranges[axis] = (0, 0); // MUTANT\n        let _ = (lo, hi);\n"),
    "scan": (neighbor, "            for dx in -2..=2 {\n", "            for dx in 0..=0 {\n"),
    "reach": (neighbor, "key[axis].saturating_sub(2)", "key[axis]"),
    "shift": (neighbor, "        let half = cutoff * recip_norms[axis];\n",
              "        let half = 0.0 * cutoff * recip_norms[axis]; // MUTANT\n"),
}[mutant]
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/geom-diff-harness" periodic 1 500 \
    | "$here/lean/.lake/build/bin/geom-check" periodic || true)"
  echo "$out" | tail -1
  if grep -q "^\(MISSING\|NOT_MINIMAL\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
