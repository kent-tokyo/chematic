#!/usr/bin/env bash
# Mutation check for `geom-check mmff`: four planted bugs in the MMFF94
# pair terms (crates/chematic-ff/src/rdkit_mmff.rs and
# rdkit_mmff/nonbonded_lanes.rs), each of which must be caught.
#   bond-grad:  the cubic coefficient 1.5·cs in the bond de/dr becomes 1.0·cs;
#   vdw-grad:   the 14 in the buffered 14-7 de/dr becomes 7;
#   ele-model:  the distance-dielectric de/dr loses its factor 2;
#   ele-energy: the 1-4 electrostatic scale in the energy becomes 0.5.
# The source files are restored on exit; the script refuses to run if they
# have local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
field="$root/crates/chematic-ff/src/rdkit_mmff.rs"
pairs="$root/crates/chematic-ff/src/rdkit_mmff/nonbonded_lanes.rs"
git -C "$root" diff --quiet -- "$field" "$pairs" \
  || { echo "refusing: $field or $pairs has local edits" >&2; exit 2; }
backups="$(mktemp -d)"
cp "$field" "$backups/field"
cp "$pairs" "$backups/pairs"
restore() { cp "$backups/field" "$field"; cp "$backups/pairs" "$pairs"; }
trap 'restore; rm -rf "$backups"' EXIT
corpus="$(mktemp)"
head -n 300 "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" > "$corpus"

status=0
for mutant in bond-grad vdw-grad ele-model ele-energy; do
  restore
  case "$mutant" in
    vdw-grad|ele-model) src="$pairs" ;;
    *) src="$field" ;;
  esac
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1:3]
if mutant == "bond-grad":
    old = "fmadd(1.5 * cs, dist_term, 1.0)"
    new = "fmadd(1.0 * cs, dist_term, 1.0)"
elif mutant == "vdw-grad":
    old = "+ 14.0) / (q + vdw1m1)"
    new = "+ 7.0) / (q + vdw1m1)"
elif mutant == "ele-model":
    old = "corr_dist = corr_dist * (corr_dist * corr_dist);\n        2.0\n"
    new = "corr_dist = corr_dist * (corr_dist * corr_dist);\n        1.0\n"
else:
    old = "sum += ele(dist, charge_term) * (if is14 { 0.75 }"
    new = "sum += ele(dist, charge_term) * (if is14 { 0.5 }"
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/geom-diff-harness" mmff-smiles 30 "$corpus" \
    | "$here/lean/.lake/build/bin/geom-check" mmff || true)"
  echo "$out" | tail -1
  if grep -q "^\(ENERGY_MISMATCH\|GRADIENT_MISMATCH\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
rm -f "$corpus"
exit "$status"
