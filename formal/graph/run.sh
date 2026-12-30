#!/usr/bin/env bash
# Differential test: Rust graph edits, MCS and SMARTS screens vs. the Lean 4 specification.
# GRAPH_MUTANT=0 skips the final mutation checks (each rebuilds chematic-smarts
# chematic-perception or chematic-smiles).
# Needs `lake` (Lean 4, version in lean/lean-toolchain) and cargo on PATH.
# Exit status is non-zero if Lean flags any Rust result as a bug.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/target}"
edit_cases="${GRAPH_EDIT_CASES:-100000}"
mcs_cases="${GRAPH_MCS_CASES:-5000}"
mcs_exact_cases="${GRAPH_MCS_EXACT_CASES:-5000}"
mcs_max_atoms="${GRAPH_MCS_MAX_ATOMS:-30}"
screen_cases="${GRAPH_SCREEN_CASES:-4096}"
screen_bond_cases="${GRAPH_SCREEN_BOND_CASES:-100000}"
atom_screen_cases="${GRAPH_ATOM_SCREEN_CASES:-20000}"
smarts_match_cases="${GRAPH_SMARTS_MATCH_CASES:-100000}"
ring_cases="${GRAPH_RING_CASES:-100000}"
cycle_cases="${GRAPH_CYCLE_CASES:-3000}"
canon_cases="${GRAPH_CANON_CASES:-5000}"
orbit_cases="${GRAPH_ORBIT_CASES:-3000}"

(cd "$here/lean" && lake build)
(cd "$here/harness" && cargo build --release --quiet)
harness="$CARGO_TARGET_DIR/release/graph-diff-harness"
check="$here/lean/.lake/build/bin/graph-check"

status=0
echo "== threshold: 128 seeded triples and fixed cases"
{ cat "$here/threshold-baseline.cases"; "$harness" threshold 7 128; } | "$check" threshold || status=1
echo "== reach: synthetic and search states"
CHEMATIC_REACH_TRACE=1 CHEMATIC_REACH_SEARCH_TRACE=1 \
  cargo test --manifest-path "$root/Cargo.toml" -p chematic-smarts --lib \
  mcs::bounds::tests::export_reach_states -- --nocapture | "$check" reach || status=1
echo "== screen: atom-only SMARTS (fixed cases + $screen_cases random cases)"
"$harness" screen 7 "$screen_cases" | "$check" screen || status=1
for seed in 1 2 3; do
  echo "== screen-bonds: bond / two-bond-path bits, seed $seed (fixed cases + $screen_bond_cases random cases)"
  "$harness" screen-bonds "$seed" "$screen_bond_cases" | "$check" screen-bonds || status=1
done
for seed in 1 2 3; do
  echo "== smarts-match: bonded SMARTS vs exhaustive Lean reference, seed $seed (fixed cases + $smarts_match_cases random cases)"
  "$harness" smarts-match "$seed" "$smarts_match_cases" | "$check" smarts-match | grep -v '^  fixed' || status=1
done
for seed in 1 2 3; do
  echo "== ring-atoms: [R] / [!R] per atom vs simple-cycle reference, seed $seed (fixed cases + $ring_cases random graphs)"
  "$harness" ring-atoms "$seed" "$ring_cases" | "$check" ring-atoms || status=1
done
echo "== ring-atoms: real molecules (<= 24 atoms)"
"$harness" ring-atoms-smiles 24 \
  "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  "$root/validation/rdkit_accuracy_split_v2/development.smi" | "$check" ring-atoms || status=1
for seed in 1 2; do
  echo "== cycle-basis: SSSR ring sets vs certified cycle basis, seed $seed (fixed cases + $cycle_cases random graphs)"
  "$harness" cycle-basis "$seed" "$cycle_cases" | "$check" cycle-basis || status=1
done
echo "== cycle-basis: real molecules (<= 30 atoms)"
"$harness" cycle-basis-smiles 30 \
  "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  "$root/validation/rdkit_accuracy_split_v2/development.smi" | "$check" cycle-basis || status=1
for seed in 1 2; do
  echo "== canon: canonical SMILES of renumberings, certified isomorphic to the input, seed $seed (fixed cases + $canon_cases random molecules)"
  "$harness" canon "$seed" "$canon_cases" | "$check" canon || status=1
done
echo "== canon: real molecules, tetrahedral stereo included (<= 80 atoms)"
"$harness" canon-smiles 80 \
  "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  "$root/validation/rdkit_accuracy_split_v2/development.smi" \
  "$root/validation/cosmolkit_comparison/corpora/stress-v1.smi" \
  "$root/validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi" | "$check" canon || status=1
for seed in 1 2; do
  echo "== orbit: orbit-pruned canonical search against every leaf, seed $seed ($orbit_cases symmetric molecules)"
  "$harness" orbit "$seed" "$orbit_cases" | "$check" orbit || status=1
done
echo "== orbit: real molecules (<= 60 atoms)"
"$harness" orbit-smiles 60 \
  "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  "$root/validation/rdkit_accuracy_split_v2/development.smi" \
  "$root/validation/cosmolkit_comparison/corpora/stress-v1.smi" \
  "$root/validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi" | "$check" orbit || status=1
for seed in 1 2; do
  echo "== atom-screen: atom-label bits, seed $seed (fixed cases + $atom_screen_cases random cases)"
  "$harness" atom-screen "$seed" "$atom_screen_cases" | "$check" atom-screen || status=1
done
echo "== atom-screen: real molecules with planted atom queries"
"$harness" atom-screen-smiles \
  "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  "$root/validation/rdkit_accuracy_split_v2/development.smi" | "$check" atom-screen || status=1
echo "== screen-bonds: real molecules with planted queries"
"$harness" screen-bonds-smiles \
  "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  "$root/validation/rdkit_accuracy_split_v2/development.smi" | "$check" screen-bonds || status=1
echo "== mcs: exact reference (fixed cases + $mcs_exact_cases random pairs, <= 6 atoms)"
"$harness" mcs-exact 7 "$mcs_exact_cases" | "$check" mcs || status=1
for seed in 1 2 3; do
  echo "== edit: random seed $seed ($edit_cases cases)"
  "$harness" edit-random "$seed" "$edit_cases" | "$check" edit || status=1
done
echo "== edit: SMILES corpora"
"$harness" edit-smiles \
  "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  "$root/validation/rdkit_accuracy_split_v2/development.smi" \
  "$root/validation/cosmolkit_comparison/corpora/stress-v1.smi" | "$check" edit || status=1
for seed in 1 2; do
  echo "== mcs: random seed $seed ($mcs_cases cases)"
  "$harness" mcs-random "$seed" "$mcs_cases" | "$check" mcs || status=1
done
echo "== mcs: molecule vs itself and a planted subgraph (<= $mcs_max_atoms atoms)"
"$harness" mcs-smiles "$mcs_max_atoms" "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  | "$check" mcs || status=1
echo "== mcs: consecutive molecule pairs (<= 24 atoms)"
"$harness" mcs-pairs 24 "$root/scripts/fixtures/chembl_accuracy_corpus_4999.smi" \
  | "$check" mcs || status=1
if [ "${GRAPH_MUTANT:-1}" != 0 ]; then
  echo "== screen-bonds: mutation check (target path keys keep direction)"
  "$here/mutate-screen-bonds.sh" || status=1
  echo "== atom-screen: mutation check (H pins the degree field, explicit H dropped, partial feature keys)"
  "$here/mutate-atom-screen.sh" || status=1
  echo "== mcs: mutation check (frontier atom always excluded, bond objective excludes it too, bond bound off by one)"
  "$here/mutate-mcs-prune.sh" || status=1
  echo "== smarts-match: mutation check (unspecified bond also matches double)"
  "$here/mutate-smarts-match.sh" || status=1
  echo "== ring-atoms: mutation check ([R] answered by the 2-core)"
  "$here/mutate-ring-atoms.sh" || status=1
  echo "== cycle-basis: mutation check (dependent ring, one ring short, scrambled ring)"
  "$here/mutate-cycle-basis.sh" || status=1
  echo "== canon: mutation check (ties left to input order, +1 charge dropped, chirality not corrected, @ as @@)"
  "$here/mutate-canon.sh" || status=1
  echo "== orbit: mutation check (every cell one orbit, unverified swap)"
  "$here/mutate-orbit.sh" || status=1
fi
exit "$status"
