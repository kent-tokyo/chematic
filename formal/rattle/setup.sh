#!/usr/bin/env bash
# Clones the maintained fork of Rattle at the commit in RATTLE_COMMIT and builds
# its proof checker, AnTT, with its second kernel, antt-core (about 15 minutes
# and 9 GiB of memory). x86-64 Linux only.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
dir="${RATTLE_DIR:-$here/.rattle}"
commit="$(cat "$here/RATTLE_COMMIT")"
if [ ! -d "$dir/.git" ]; then
  git init -q "$dir"
  git -C "$dir" remote add origin https://github.com/rattlelang/rattle
fi
git -C "$dir" fetch -q --depth 1 origin "$commit"
git -C "$dir" checkout -q --detach "$commit"
(cd "$dir/antt" && cargo build --release -p antt -p antt-core)
