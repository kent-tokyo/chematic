#!/usr/bin/env bash
# Checks the AnTT proofs, then judges what chematic computed with the proved
# models. Run setup.sh first. RATTLE_MUTANT=0 skips the mutation check.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
# CI toolchain actions turn this off; the mutation check needs it to stay quick.
export CARGO_INCREMENTAL=1
rattle="$(cd "${RATTLE_DIR:-$here/.rattle}" && pwd)"
antt="$rattle/antt/target/release/antt"
[ -x "$antt" ] || { echo "no AnTT at $antt: run $here/setup.sh" >&2; exit 2; }
work="$CARGO_TARGET_DIR/formal-rattle"

rm -rf "$work"
mkdir -p "$work"
cp -r "$here/antt/src" "$work/src"
cat > "$work/antt-project.json" <<EOF
{"name": "chematic", "mounts": {"std": "$rattle/antt/lib", "native": "$rattle/antt/lib/native"}, "native-extensions": ["nat"]}
EOF
export ANTT_CACHE_DIR="$work/cache"

echo "== proofs: every module, no cache, no holes, no added axioms"
"$antt" check --no-cache "$work/src"

(cd "$here/harness" && cargo build --release --quiet)
echo "pub mod Cases" >> "$work/src/Lib.antt"
status=0
for seed in 1 2 3 4 5; do
  echo "== bit vectors, similarity, ring labels and graphs: seed $seed"
  "$here/judge.sh" "$seed" 200 || status=1
done
if [ "${RATTLE_MUTANT:-1}" != 0 ]; then
  echo "== mutation check: wrong variants of the checked Rust files"
  python3 "$here/mutate.py" || status=1
fi
exit "$status"
