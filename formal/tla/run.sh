#!/usr/bin/env bash
# Model-check every TLA+ model in formal/tla with TLC (see README.md).
#   formal/tla/run.sh
# Needs java, curl and sha256sum. TLA_JAR points at an existing tla2tools.jar;
# otherwise the pinned release is downloaded once into formal/tla/.cache/.
# Each model also has a "before" configuration that must still be violated:
# a model that no longer finds the bug it was written for proves nothing.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
version=1.7.4
sha256=936a262061c914694dfd669a543be24573c45d5aa0ff20a8b96b23d01e050e88
jar="${TLA_JAR:-$here/.cache/tla2tools-$version.jar}"
if [ ! -f "$jar" ]; then
  mkdir -p "$(dirname "$jar")"
  curl -sSfL -o "$jar.part" \
    "https://github.com/tlaplus/tlaplus/releases/download/v$version/tla2tools.jar"
  mv "$jar.part" "$jar"
fi
echo "$sha256  $jar" | sha256sum -c --quiet -

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
status=0

# check MODEL CONFIG EXPECTED  (EXPECTED: "ok" or the violated invariant)
check() {
  local out
  cp "$here/$1.tla" "$here/$2.cfg" "$work/"
  out="$(cd "$work" && java -XX:+UseParallelGC -cp "$jar" tlc2.TLC \
    -workers auto -config "$2.cfg" "$1.tla" 2>&1)" || true
  if [ "$3" = ok ]; then
    if grep -q "^Model checking completed. No error has been found." <<<"$out"; then
      echo "ok       $2: $(grep -o '[0-9]* distinct states found' <<<"$out" | tail -1)"
      return
    fi
  elif grep -q "^Error: Invariant $3 is violated." <<<"$out"; then
    echo "expected $2: $3 is violated"
    return
  fi
  echo "$out" | tail -40
  echo "FAILED   $2 (expected $3)" >&2
  status=1
}

check Release Release ok
check Release Release.npm-unchecked OneCommit
check HttpSlots HttpSlots ok
check HttpSlots HttpSlots.spawn-panics LoopUp
check Snapshot Snapshot ok
check Snapshot Snapshot.library-only ok
check Snapshot Snapshot.no-dir-sync Durable
check Snapshot Snapshot.delete-first Durable
check Snapshot Snapshot.no-file-sync NoTornFile
check Resume Resume ok
check Resume Resume.no-input-check SameAsUninterrupted
check Resume Resume.no-length-check SameAsUninterrupted
check Resume Resume.no-sync RefusedOnlyForChangedInput
check ReaderPool ReaderPool ok
check ReaderPool ReaderPool.blocking-lock ChildNeverStuck
check ReaderAhead ReaderAhead ok
check ReaderAhead ReaderAhead.no-gate QuietFork
check ReaderAhead ReaderAhead.no-reset ChildGateOpen
check ReaderAhead ReaderAhead.inherited-count ChildNeverStuck
check ReaderAhead ReaderAhead.drop-channel ChildNeverStuck
check SharedOffset SharedOffset ok
check SharedOffset SharedOffset.seek-read RightRecord
exit "$status"
