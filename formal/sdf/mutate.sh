#!/usr/bin/env bash
# Mutation check for `sdf-check`: each mutant in mutants.py puts one wrong step
# into one of the SDF splitters in crates/chematic-mol (restored on exit), and
# the differential test must report the expected verdict. Refuses to run if the
# file has local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
backup="$(mktemp)"
src=""
restore() { [ -z "$src" ] || cp "$backup" "$src"; }
trap 'restore; rm -f "$backup"' EXIT
check="$here/lean/.lake/build/bin/sdf-check"
harness="$CARGO_TARGET_DIR/release/sdf-diff-harness"

status=0
count="$(python3 "$here/mutants.py" count)"
for ((m = 0; m < count; m++)); do
  file="$root/$(python3 "$here/mutants.py" file "$m")"
  git -C "$root" diff --quiet -- "$file" || { echo "refusing: $file has local edits" >&2; exit 2; }
  cp "$file" "$backup"
  src="$file"
  name="$(python3 "$here/mutants.py" apply "$m" "$src")"
  expect="$(python3 "$here/mutants.py" expect "$m")"
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$harness" 1 6000 | "$check" || true)"
  cp "$backup" "$src"
  src=""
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
