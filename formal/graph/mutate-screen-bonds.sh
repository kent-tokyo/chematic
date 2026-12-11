#!/usr/bin/env bash
# Mutation check for the bond / two-bond-path screen: make the *target* side
# keep the direction a path is read in (the query side stays unordered), and
# require that `graph-check screen-bonds` rejects the fixed cases. The source
# file is restored on exit; the script refuses to run if it has local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-smarts/src/match_vf2/prefilter.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

python3 - "$src" <<'PY'
import sys
path = sys.argv[1]
text = open(path).read()
call = "\n                path_signature(a, middle, c, &mut signature);\n"
assert text.count(call) == 1, "target path call not found"
text = text.replace(call, "\n                directed_path_signature(a, middle, c, &mut signature);\n")
text += """
// MUTANT: target paths keep their traversal direction.
fn directed_path_signature(a: u8, middle: u8, c: u8, signature: &mut [u64; 24]) {
    if a == 0 || middle == 0 || c == 0 {
        return;
    }
    let key = ((a as u32) << 16 | (middle as u32) << 8 | c as u32).wrapping_mul(0x9e3779b9);
    let bit = (key ^ (key >> 16)) as usize & 511;
    signature[16 + bit / 64] |= 1u64 << (bit % 64);
}
"""
open(path, "w").write(text)
PY

(cd "$here/harness" && cargo build --release --quiet)
out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" screen-bonds 1 0 \
  | "$here/lean/.lake/build/bin/graph-check" screen-bonds || true)"
echo "$out"
# The target `ONC` lists N's neighbours as O, C: a directed key misses C-N-O.
for expect in "TARGET_BITS fixed-cno-reversed-target" "SCREEN_DROPS_MATCH fixed-cno-reversed-target" \
  "PREPARED_DIFFERS fixed-cno-reversed-target"; do
  grep -q "^$expect" <<<"$out" || { echo "mutant survived: no '$expect'" >&2; exit 1; }
done
echo "mutant killed"
