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

echo "== control: both checkers refuse a proof that rests on an axiom"
bad="$work/control"
mkdir -p "$bad/src"
sed 's/"chematic"/"control"/' "$work/antt-project.json" > "$bad/antt-project.json"
echo "pub mod Bad" > "$bad/src/Lib.antt"
cat > "$bad/src/Bad.antt" <<EOF
from Prim.Native.Nat use ℕ
from std.Path use ◌≡◌
axiom cheat : ◌≡◌ {A = ℕ} 0 1
pub bad : ◌≡◌ {A = ℕ} 0 1
bad = cheat
EOF
control() { ANTT_CACHE_DIR="$bad/$1" "$antt" check "${@:2}" "$bad/src" > "$bad/$1.txt" 2>&1; }
if control refused; then echo "antt check accepted an axiom" >&2; exit 1; fi
# (allowed by name, the same text passes: it was refused for the axiom alone)
control allowed --allow-axioms control.Bad.cheat || { cat "$bad/allowed.txt" >&2; exit 1; }
if "$rattle/antt/target/release/antt-core" --allow-native-ext nat --show control.Bad.bad "$bad/allowed" > "$bad/core.txt" 2>&1; then
  echo "antt-core accepted an axiom" >&2
  exit 1
fi
grep -i cheat "$bad/core.txt" || { cat "$bad/core.txt" >&2; exit 1; }

# (its cache folder is new, so nothing is taken from an earlier run)
echo "== proofs: every module, empty cache, no holes, no added axioms"
"$antt" check "$work/src"
echo "== proofs again: every finished term, by the second kernel"
"$here/recheck.sh" "$ANTT_CACHE_DIR" > "$work/statements.txt" || { tail -n 20 "$work/statements.txt" >&2; exit 1; }
tail -n 1 "$work/statements.txt"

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
