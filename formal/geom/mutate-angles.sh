#!/usr/bin/env bash
# Mutation check for `geom-check angle`: five planted bugs in the MMFF94 angle,
# torsion and out-of-plane terms, each of which must be caught.
#   angle-grad:  the factor 1.5 in the angle-bend de/dtheta becomes 1.0;
#   stbn-grad:   the j atom of a stretch-bend loses the second bond's share;
#   torsion-sin: the sin 2phi factor of the torsion de/dphi is halved;
#   torsion-xyz: one component of calc_torsion_grad changes sign;
#   oop-energy:  the out-of-plane energy factor 0.5 becomes 0.25.
# The source files are restored on exit; the script refuses to run if they
# have local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
field="$root/crates/chematic-ff/src/rdkit_mmff.rs"
angles="$root/crates/chematic-ff/src/rdkit_mmff/angles.rs"
fp="$root/crates/chematic-ff/src/rdkit_fp.rs"
git -C "$root" diff --quiet -- "$field" "$angles" "$fp" \
  || { echo "refusing: the MMFF sources have local edits" >&2; exit 2; }
backups="$(mktemp -d)"
cp "$field" "$backups/field"
cp "$angles" "$backups/angles"
cp "$fp" "$backups/fp"
restore() { cp "$backups/field" "$field"; cp "$backups/angles" "$angles"; cp "$backups/fp" "$fp"; }
corpus="$(mktemp)"
trap 'restore; rm -rf "$backups" "$corpus"' EXIT
head -n 100 "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" > "$corpus"

status=0
for mutant in angle-grad stbn-grad torsion-sin torsion-xyz oop-energy; do
  restore
  case "$mutant" in
    angle-grad|stbn-grad) src="$angles" ;;
    torsion-xyz) src="$fp" ;;
    *) src="$field" ;;
  esac
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1:3]
old, new = {
    "angle-grad": ("fmadd(1.5 * cb, angle_term, 1.0)", "fmadd(1.0 * cb, angle_term, 1.0)"),
    "stbn-grad": ("fmadd(-p12[c], fc1, -(p32[c] * fc2))", "fmadd(-p12[c], fc1, 0.0)"),
    "torsion-sin": ("2.0 * v2 * sin2", "1.0 * v2 * sin2"),
    "torsion-xyz": ("two(dc[2], r[1][y], dc[1], r[1][z]),", "two(dc[2], r[1][y], -dc[1], r[1][z]),"),
    "oop-energy": ("total += 0.5 * c2 * koop * chi * chi;", "total += 0.25 * c2 * koop * chi * chi;"),
}[mutant]
text = open(path).read()
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/geom-diff-harness" angle-smiles 30 "$corpus" \
    | "$here/lean/.lake/build/bin/geom-check" angle || true)"
  echo "$out" | tail -1
  if grep -q "^\(OOP_MISMATCH\|ENERGY_MISMATCH\|GRADIENT_MISMATCH\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
restore
(cd "$here/harness" && cargo build --release --quiet)
exit "$status"
