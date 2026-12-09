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
