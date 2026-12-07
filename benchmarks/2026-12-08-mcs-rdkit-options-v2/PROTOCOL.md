# MCS RDKit options vs RDKit, time budget only: pre-registered protocol (2026-12-08)

Follow-up to [2026-12-07-mcs-rdkit-options](../2026-12-07-mcs-rdkit-options/PROTOCOL.md).
Its last held-out run (rows 3000–4999) left 86 of 1,608 comparisons
unscored: 45 `timeout` (41 of them RDKit alone at 10 s) and 41 `limit`
(chematic's default 1M search-node limit). This protocol is written and
committed **before** any of the unseen rows below are run.

## What changed in chematic

- `seed_smarts`: the search grows only from placements of the seed match
  (as RDKit does), instead of searching everything and keeping mappings that
  contain the seed.
- `complete_rings_only`: subtrees whose selected rings can no longer be
  completed are pruned; the search grows on RDKit's query input (fewest
  bonds) so that this check applies.

## What is compared

Same harness, configurations, inputs and criteria as the 2026-12-07
protocol ([`mcs_rdkit_options_differential.py`](../../scripts/validation/mcs_rdkit_options_differential.py),
RDKit 2026.9.3 `rdFMCS.FindMCS`, RDKit-canonical SMILES for both engines,
chematic `bond_count_first=True` and `bond_compare="order"`, pairs every 10th
row, groups of 4 every 40th row), with two changes, fixed here:

1. **Same budget for both engines**: both get 10 s; chematic's search-node
   limit is off (`--max-search-nodes none`), so time is the only limit, as
   for RDKit.
2. **Longer RDKit reference**: when RDKit is canceled at 10 s it is run again
   for up to 60 s (`--reference-timeout-s 60`) and chematic's 10 s result is
   scored against that run.

Run by `.github/workflows/mcs-rdkit-options-v2.yml` on GitHub-hosted
`ubuntu-latest` runners, one job per 500-row chunk listed in
[`sets.json`](sets.json). Results: `results/rows-<set>.json.gz` and
`results/summary.json`.

## Statuses

- `match`: equal atom and bond counts, and chematic's SMARTS matches the
  inputs that must contain it (criterion 1 of the 2026-12-07 protocol).
- `rdkit_smaller`: chematic larger and RDKit confirms the larger mapping
  satisfies the options (criterion 4 of the 2026-12-07 protocol, unchanged).
- `rdkit_timeout`: RDKit is still canceled after 60 s; chematic finished
  within 10 s with a result at least as large as RDKit's partial one that
  matches the inputs.
- `timeout`: both engines hit 10 s (RDKit canceled at 10 s and chematic
  timed out). Listed, not scored either way.
- `chematic_timeout`, `limit`: chematic did not finish although RDKit did.
- `mismatch`, `error`: as before.

## Stage 1: seen rows (development check, already exposed)

`rdkit-js-browser-10k-v1.smi` rows 0–999, 3000–4999 and 6000–9999, and the
64 pinned cases in `validation/trust_holdouts/v2/mcs-comparison.jsonl`. These
were used during development of the 2026-12-07 work (and rows 3000–4999 for
this change), so they show regressions and how many of the 86 unscored
comparisons are now settled, not generalization.

## Stage 2: unseen rows (registered now, run once with the final code)

`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` rows **1000–2999
and 5000–5999** (six chunks of 500 rows). No MCS options comparison has run
on these rows. They are run only after stage 1 is reviewed and the code is
final; `sets.json` is then switched to these six chunks and nothing else.

## Pass criteria (stated before the stage 2 run)

1. Zero `mismatch` and zero `error`.
2. Zero `chematic_timeout` and zero `limit`: chematic finishes every
   comparison RDKit finishes within the same 10 s.
3. `timeout` rows (both engines at the limit) are listed with their counts
   and are not scored; `rdkit_timeout` rows are listed as comparisons only
   chematic completed.

A miss is published as a miss, with the rows.
