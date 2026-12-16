#!/usr/bin/env bash
# Mutation check for `graph-check atom-screen`: three planted bugs in the
# atom-label screen of PreparedQuery, each of which must be caught.
#   hfield:     `[H<n>]` pins the degree field instead of the hydrogen count
#               (the label is no longer necessary: LABEL_NOT_NECESSARY);
#   explicit-h: target hydrogen counts leave out explicit H neighbours
#               (`[H]C([H])([H])[H]` loses its CH4 label: LABEL_NOT_NECESSARY,
#               SCREEN_DROPS_MATCH);
#   partial:    a query requires a feature key when its mask covers only part
#               of the feature (QUERY_BITS, SCREEN_DROPS_MATCH).
# The source files are restored on exit; the script refuses to run if they
# have local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
set_rs="$root/crates/chematic-smarts/src/match_vf2/set.rs"
prefilter="$root/crates/chematic-smarts/src/match_vf2/prefilter.rs"
git -C "$root" diff --quiet -- "$set_rs" "$prefilter" || { echo "refusing: screen sources have local edits" >&2; exit 2; }
backup="$(mktemp -d)"
cp "$set_rs" "$backup/set.rs"
cp "$prefilter" "$backup/prefilter.rs"
trap 'cp "$backup/set.rs" "$set_rs"; cp "$backup/prefilter.rs" "$prefilter"; rm -rf "$backup"' EXIT

status=0
for mutant in hfield explicit-h partial; do
  cp "$backup/set.rs" "$set_rs"
  cp "$backup/prefilter.rs" "$prefilter"
  python3 - "$set_rs" "$prefilter" "$mutant" <<'PY'
import sys
set_rs, prefilter, mutant = sys.argv[1:4]
if mutant == "hfield":
    path = set_rs
    old = "AtomPrimitive::HCount(h) => (0xFF << H_SHIFT, u64::from(*h) << H_SHIFT),"
    new = "AtomPrimitive::HCount(h) => (0xFF << D_SHIFT, u64::from(*h) << D_SHIFT), // MUTANT"
elif mutant == "explicit-h":
    path = set_rs
    old = "let hcount = (explicit_h as u8).wrapping_add(bracket_h);"
    new = "let hcount = bracket_h; // MUTANT\n    let _ = explicit_h;"
else:
    path = prefilter
    old = "        if mask & feature == feature {\n"
    new = "        if mask & feature != 0 { // MUTANT\n"
text = open(path).read()
assert text.count(old) >= 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" atom-screen 1 2000 \
    | "$here/lean/.lake/build/bin/graph-check" atom-screen || true)"
  echo "$out" | tail -1
  if grep -q "^\(LABEL_NOT_NECESSARY\|QUERY_BITS\|TARGET_BITS\|SCREEN_DROPS_MATCH\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
