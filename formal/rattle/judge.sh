#!/usr/bin/env bash
# judge.sh SEED CASES: runs the harness and lets the models judge its output.
# Exit 0: all cases agree. Exit 1: the harness or a case failed. Needs the
# work directory that run.sh prepares.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
rattle="$(cd "${RATTLE_DIR:-$here/.rattle}" && pwd)"
work="$CARGO_TARGET_DIR/formal-rattle"
export ANTT_CACHE_DIR="$work/cache"

"$CARGO_TARGET_DIR/release/rattle-diff-harness" "$1" "$2" > "$work/src/Cases.antt" || exit 1
rejected="$("$rattle/antt/target/release/antt" nf "$work/src/Cases.antt" result 2>/dev/null)"
if [ "$rejected" != "[]" ]; then
  echo "cases rejected by the models: $rejected" >&2
  exit 1
fi
echo "$2 cases agree"
