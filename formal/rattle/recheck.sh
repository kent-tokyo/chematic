#!/usr/bin/env bash
# recheck.sh DIR: has AnTT's second kernel (`antt-core`, the one with a proof
# behind it) check every finished term in the cache folder DIR again, without
# the elaborator. It accepts no axiom and no hole, and prints what each theorem
# of Statements.antt states, down to the definitions it mentions.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
rattle="$(cd "${RATTLE_DIR:-$here/.rattle}" && pwd)"
names="$(sed -n 's/^\([a-z][a-z0-9-]*\) : .*/\1/p' "$here/antt/src/Statements.antt")"
args=()
for name in $names; do args+=(--show "chematic.Statements.$name"); done
"$rattle/antt/target/release/antt-core" --allow-native-ext nat -j "$(nproc)" "${args[@]}" "$1"
