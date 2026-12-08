# MCS with chematic's default search-node limit vs RDKit (2026-12-08)

An external review asked for the MCS completion rate and p95 time with
chematic's **default** search-node limit (1,000,000 nodes; earlier records
turned it off). Pre-registered in [PROTOCOL.md](PROTOCOL.md) (with an
addendum written before any unseen result was seen). RDKit 2026.9.3
`rdFMCS.FindMCS` gets 10 s and, when canceled, a 60 s re-run; chematic has
no default time limit (a 60 s guard was never reached). GitHub-hosted
`ubuntu-latest`, CPython 3.12. 1,860 comparisons per set: pairs every 10th
row with the call without options plus 7 option settings, and groups of 4
every 40th row with the call without options plus 4 threshold settings.

## Unseen rows (rdkit-js-browser-candidates-v1 rows 10008–11999)

| | chematic before fix (`33022399`) | **chematic after fix (`692fa1c9`)** | RDKit 2026.9.3 |
|---|---:|---:|---:|
| Completed, all calls | 1,820 / 1,860 (97.8%) | **1,856 / 1,860 (99.8%)** | 1,856 / 1,860 (99.8%) |
| Completed, calls without options | 215 / 252 (85.3%) | **251 / 252** | 251 / 252 |
| Completed, calls with options | 1,605 / 1,608 | 1,605 / 1,608 | 1,605 / 1,608 |
| Time per call p50 / p95 / p99 | 1.0 / 33.1 / 207 ms | **0.9 / 18.0 / 57.9 ms** | 1.4 / 71.1 / 624 ms |
| Mismatches | 0 | **0** | — |

After the fix, the 4 calls chematic does not finish (node limit) are the
4 RDKit does not finish even in 60 s (row 10128, a 55-atom pair, and the
group starting there); chematic stops after 0.5–13 s. Two calls are
`rdkit_smaller`: chematic's MCS is larger and RDKit confirms it satisfies
the options. Times include stopping at a limit; RDKit times are of the
first (10 s) run.

## Seen rows (rdkit-js-browser-10k-v1 rows 3000–4999)

Development rows (the 2026-12-07 run hit the default limit 41 times here).

| | before fix | **after fix** | RDKit |
|---|---:|---:|---:|
| Completed, all calls | 1,791 / 1,860 | **1,834 / 1,860** | 1,794 / 1,860 |
| Completed, calls without options | 206 / 252 | **249 / 252** | 246 / 252 |
| Time per call p50 / p95 / p99 | 1.4 / 163 / 1,477 ms | **1.1 / 35.5 / 1,146 ms** | 1.8 / 1,973 / 10,373 ms |
| Mismatches | 0 | **0** | — |

All 26 remaining node-limit stops are calls where RDKit is still canceled
after 60 s (including the rapamycin analogs, rows 3120 and 3240).

## What changed

Three or more inputs used to be mapped all at once, which multiplies the
branching with each input; 37 of 252 unseen calls without options (all
groups of 4) hit the node limit, where RDKit takes milliseconds. They now
use the subgraph search already used for `threshold < 1` (connected
subgraphs of the input with the fewest bonds, containment tested in every
other input), as RDKit does, unless `match_chiral_tag`,
`complete_rings_only`, ring fusion or a seed is set. Pairs are unchanged.

## Files

- Harness: [`mcs_default_limit_run.py`](../../scripts/validation/mcs_default_limit_run.py)
  (wrapper of [`mcs_rdkit_options_differential.py`](../../scripts/validation/mcs_rdkit_options_differential.py)),
  [`mcs_default_limit_summary.py`](../../scripts/validation/mcs_default_limit_summary.py),
  workflow `.github/workflows/mcs-default-limit.yml`, chunks in [`sets.json`](sets.json).
- After fix: [`results/`](results/) (run
  [48048067216](https://github.com/kent-tokyo/chematic/actions/runs/48048067216));
  before fix: [`results-before-33022399/`](results-before-33022399/) (run
  [48035867626](https://github.com/kent-tokyo/chematic/actions/runs/48035867626)).
  `rows-<set>.json.gz` per call, `summary.json` statuses, `timing.json`
  completion and percentiles.
