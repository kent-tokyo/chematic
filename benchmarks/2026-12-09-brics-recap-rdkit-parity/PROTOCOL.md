# BRICS / RECAP vs RDKit 2026.09.3 — protocol (pre-registered 2026-12-09)

Feature: `chematic_rxn::fragmentation` (Python: `brics_decompose`,
`find_brics_bonds`, `break_brics_bonds`, `recap_decompose`), an
RDKit-compatible port of `rdkit.Chem.BRICS` and `rdkit.Chem.Recap`.

Harness: `scripts/validation/brics_recap_rdkit_parity.py` against the
`fragmentation_dump` example. Lanes (exact comparison of values):

| lane | RDKit call |
|---|---|
| find_bonds | `list(BRICS.FindBRICSBonds(m))` (order and labels) |
| break | `MolToSmiles(BRICS.BreakBRICSBonds(m))` |
| decompose | `sorted(BRICS.BRICSDecompose(m))` |
| keep_non_leaf | `sorted(BRICSDecompose(m, keepNonLeafNodes=True))` |
| single_pass | `sorted(BRICSDecompose(m, singlePass=True))` |
| recap_leaves | `sorted(Recap.RecapDecompose(m).GetLeaves())` |
| recap_all | `sorted(Recap.RecapDecompose(m).GetAllChildren())` |

A row where RDKit's Python raises counts as `both_error` only if chematic
also returns an error.

Sets:

- **Dev**: `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`
  (first 300 rows used during development: 300/300 exact on every lane
  after the stereo fix to `break_brics_bonds`).
- **Unseen**: `scripts/fixtures/nci_first_5k_smiles_only.smi`, not run
  against this feature before this protocol was committed.

Gate: zero `differ`, `chematic_error` and `rdkit_error_only` rows on both
sets. Results: `.github/workflows/brics-recap-rdkit-parity.yml` artifacts.

## Amendment 2026-12-23: time limit on RDKit calls

The workflow did not finish on any of the release tags v1.3.7 to v1.3.12:
three dev shards reached the 120-minute job limit while RDKit's Python
BRICS/RECAP code enumerated a few polyacylated sugars and tannins. Each RDKit
call is now limited to 60 s. A call over the limit is counted as
`rdkit_timeout`, not compared, and listed with its SMILES in the report; it
neither passes nor fails the gate, so a result must be quoted with that count.
The lanes, sets and gate are otherwise unchanged.
