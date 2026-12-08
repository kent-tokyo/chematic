# MCS with chematic's default search-node limit vs RDKit: protocol (2026-12-08)

Written and committed before the unseen rows below are run.

The [2026-12-08 v2 comparison](../2026-12-08-mcs-rdkit-options-v2/README.md)
turned chematic's search-node limit off. An external review asked for the
completion rate and p95 run time with chematic's **default** limit, which is
what a user gets.

## What is compared

Harness: [`mcs_default_limit_run.py`](../../scripts/validation/mcs_default_limit_run.py),
a thin wrapper around the v2 harness
[`mcs_rdkit_options_differential.py`](../../scripts/validation/mcs_rdkit_options_differential.py)
(same inputs, statuses and match criteria; RDKit 2026.9.3 `rdFMCS.FindMCS`
with `maximizeBonds`; chematic `bond_count_first=True`,
`bond_compare="order"`). Changes, fixed here:

1. chematic keeps its default limit of 1,000,000 search nodes
   (`--max-search-nodes default`). chematic has no default time limit; a
   60 s wall-clock guard only stops runaway calls.
2. RDKit gets 10 s; when canceled it is re-run for up to 60 s and chematic is
   scored against that run (as in v2).
3. The call **without options** is compared too, besides the v2 option
   configurations (pairs: 1 + 7 configurations; groups of 4: 1 + 4).

Inputs: pairs every 10th row, groups of 4 every 40th row.

- **unseen**: `validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi`
  rows 10008–11999 (the 1,992 rows not in the 10k development corpus). No
  MCS comparison has used them (earlier uses: 3D embedding 2026-11-30,
  fingerprint/standardization holdout U1 2026-12-08).
- **seen**: `rdkit-js-browser-10k-v1.smi` rows 3000–4999, where the
  2026-12-07 run with the default limit hit it 41 times. Development rows;
  shows the change since then, not generalization.

Run once by `.github/workflows/mcs-default-limit.yml` on `ubuntu-latest`.

## Reported

Per set, for all calls, the call without options and the option calls:

- chematic completion rate: returned a result proved optimal (no `limit`,
  no timeout, no error);
- RDKit completion rate: not canceled within 10 s;
- p50 / p90 / p95 / p99 / max wall-clock time per call for each engine. A
  call that stops at a limit counts with the time it took to stop;
- statuses as in v2 (`mismatch`, `limit`, …).

No pass threshold: the numbers are published as measured. Any `mismatch` is
listed with its rows.

## Addendum (2026-12-08, written before any unseen result was seen)

While the first run (commit `33022399`, chematic as on `main`) was in
progress, a local check on the 10k development corpus showed that three or
more inputs often hit the default limit (groups of 4 every 40th row: 104 of
250 with the bond objective, 147 of 250 with the atom objective). chematic
now searches such inputs as RDKit does (connected subgraphs of the query
input, containment tested in every target), unless an option the
subgraph search does not support is set (`match_chiral_tag`,
`complete_rings_only`, ring fusion, seed). On the same development groups
it hit no limit and gave the same atom/bond counts wherever both searches
finished. The fix was designed on development rows only. The same sets are
then run a second time on the fixed commit; both runs are reported.
