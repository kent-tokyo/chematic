#!/usr/bin/env bash
# Mutation check for `fp-check delta`: each mutant in mutants.py puts one
# wrong step into crates/chematic-fp/src/search/dynamic_delta.rs (restored on
# exit), and the differential test must report the expected verdict. Refuses to run if the file has local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-fp/src/search/dynamic_delta.rs"
export MUTANT_SET=delta
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT
check="$here/lean/.lake/build/bin/fp-check"
harness="$CARGO_TARGET_DIR/release/fp-diff-harness"

status=0
count="$(python3 "$here/mutants.py" count)"
for ((m = 0; m < count; m++)); do
  name="$(python3 "$here/mutants.py" apply "$m" "$src")"
  expect="$(python3 "$here/mutants.py" expect "$m")"
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$harness" delta 1 6000 | "$check" delta || true)"
  cp "$backup" "$src"
  if grep -q "^$expect " <<<"$out"; then
    echo "mutant killed: $name ($expect)"
  else
    echo "$out" | tail -5
    echo "mutant survived: $name (no $expect)" >&2
    status=1
  fi
done
(cd "$here/harness" && cargo build --release --quiet)
exit "$status"
