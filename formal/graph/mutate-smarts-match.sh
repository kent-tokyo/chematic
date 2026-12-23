#!/usr/bin/env bash
# Mutation check for `graph-check smarts-match`: let an unspecified SMARTS
# bond (`CC`) also match a double bond, and require the Lean reference to
# report false positives on the fixed cases. The source file is restored on
# exit; the script refuses to run if it has local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-smarts/src/match_vf2/primitives.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

python3 - "$src" <<'PY'
import sys
path = sys.argv[1]
text = open(path).read()
arm = "        BondQuery::Any => matches!(\n            order,\n            BondOrder::Single\n"
assert text.count(arm) == 1, "unspecified-bond arm not found"
text = text.replace(arm, arm + "                | BondOrder::Double // MUTANT\n")
open(path, "w").write(text)
PY

(cd "$here/harness" && cargo build --release --quiet)
out="$("$CARGO_TARGET_DIR/release/graph-diff-harness" smarts-match 1 0 \
  | "$here/lean/.lake/build/bin/graph-check" smarts-match || true)"
echo "$out" | grep -v '^  fixed'
for expect in "FALSE_POSITIVE plain fixed-unspecified-not-double" \
  "FALSE_POSITIVE prepared fixed-unspecified-not-double"; do
  grep -q "^$expect" <<<"$out" || { echo "mutant survived: no '$expect'" >&2; exit 1; }
done
echo "mutant killed"
