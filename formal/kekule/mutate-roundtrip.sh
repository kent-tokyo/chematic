#!/usr/bin/env bash
# Mutation check for `kekule-check roundtrip`: two planted bugs in the rule
# that decides which aromatic atoms must take a ring double bond
# (`atom_must_be_matched`, crates/chematic-core/src/kekulization.rs). The
# existing `kekule-check` takes that rule as an input, so it cannot see them;
# the valence-preserving round trip must.
#   exocyclic: an atom with an exocyclic double bond (2-pyridone's C=O carbon)
#              must also take a ring double bond;
#   substituted-n: a neutral N or P with a non-aromatic substituent (N-methyl
#              pyrrole) must take a ring double bond.
# The source file is restored on exit; the script refuses to run if it has
# local edits.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
src="$root/crates/chematic-core/src/kekulization.rs"
git -C "$root" diff --quiet -- "$src" || { echo "refusing: $src has local edits" >&2; exit 2; }
backup="$(mktemp)"
cp "$src" "$backup"
trap 'cp "$backup" "$src"; rm -f "$backup"' EXIT

status=0
for mutant in exocyclic substituted-n; do
  cp "$backup" "$src"
  python3 - "$src" "$mutant" <<'PY'
import sys
path, mutant = sys.argv[1], sys.argv[2]
text = open(path).read()
if mutant == "exocyclic":
    old = "        _ if mol.neighbors(idx).any(|(_, bidx)| {"
    new = "        _ if false && mol.neighbors(idx).any(|(_, bidx)| { // MUTANT"
else:
    old = "        7 | 15 if atom.charge == 0 && has_non_aromatic_substituent(mol, idx) => false,"
    new = "        7 | 15 if false && has_non_aromatic_substituent(mol, idx) => false, // MUTANT"
assert text.count(old) == 1, f"{mutant}: site not found"
open(path, "w").write(text.replace(old, new))
PY
  (cd "$here/harness" && cargo build --release --quiet)
  out="$("$CARGO_TARGET_DIR/release/kekule-diff-harness" roundtrip \
    "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
    | "$here/lean/.lake/build/bin/kekule-check" roundtrip || true)"
  echo "$out" | tail -2
  if grep -q "^\(INVALID_ROUNDTRIP\|ROUNDTRIP_ERR\) " <<<"$out"; then
    echo "mutant '$mutant' killed"
  else
    echo "mutant '$mutant' survived" >&2
    status=1
  fi
done
exit "$status"
