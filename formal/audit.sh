#!/usr/bin/env bash
# Lean audit of one formal project (see formal/README.md):
#   formal/audit.sh graph|kekule
# Builds the project, then checks axioms (no sorry) of every theorem in it and
# compares statement hashes with formal/<project>/statements.lock.
# AUDIT_UPDATE=1 rewrites the lock instead. Needs `lake` (Lean 4) on PATH.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/.." && pwd)"
project="${1:?usage: formal/audit.sh graph|kekule}"
lean_dir="$here/$project/lean"
modules="$(python3 - "$root/formal/catalog.json" "$project" <<'PY'
import json, sys
catalog = json.load(open(sys.argv[1]))
print(" ".join(catalog["projects"][sys.argv[2]]["imports"]))
PY
)"
(cd "$lean_dir" && lake build)
script="$(mktemp --suffix=.lean)"
trap 'rm -f "$script"' EXIT
{
  echo "import Lean"
  for m in $modules; do echo "import $m"; done
  cat "$here/audit/Audit.lean"
} > "$script"
cd "$root"
AUDIT_PROJECT="$project" AUDIT_CATALOG="$root/formal/catalog.json" \
  AUDIT_LOCK="$root/formal/$project/statements.lock" \
  bash -c "cd '$lean_dir' && lake env lean '$script'"
