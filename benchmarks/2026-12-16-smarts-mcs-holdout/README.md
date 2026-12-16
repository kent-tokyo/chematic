# SMARTS and MCS with default settings vs RDKit: holdout results (2026-12-16)

Pre-registered in [PROTOCOL.md](PROTOCOL.md) (merged in #2222 before the
molecules were selected). Run once by `.github/workflows/smarts-mcs-holdout.yml`,
[run 49719621437](https://github.com/kent-tokyo/chematic/actions/runs/49719621437),
on `ubuntu-latest`, CPython 3.12, with a wheel built from source commit
`e03e2696d0f0f2d96371e2fe0f54752314e4ebf6` (the change that makes the Python
MCS defaults RDKit's) against the published RDKit 2026.9.3 wheel.

Holdout: 2,000 ChEMBL 36 molecules (10,993 digest-selected candidates;
selection SHA-256 `084dda66…2453` in [select.json](results/select.json)).
An earlier dispatch on `4afb16cb` stopped while downloading ChEMBL, before
any molecule was selected; the workflow then retried the download.

## MCS: `find_mcs_smarts_checked(mols)` vs `rdFMCS.FindMCS(mols, timeout=10)`

| | chematic | RDKit 2026.9.3 |
|---|---:|---:|
| Completed calls (500 pairs + 100 groups of 3) | 600 / 600 | 600 / 600 |
| Same atom and bond counts, SMARTS found in every input | **600 / 600** | — |
| Time per call p50 / p95 / p99 | 0.9 / 9.0 / 39.0 ms | 1.8 / 24.8 / 102.1 ms |
| Total | 1.8 s | 5.4 s |

## SMARTS: `Mol.find_matches(q)` vs `GetSubstructMatches(q, maxMatches=10000)`

| | |
|---|---:|
| Molecule × query pairs (2,000 × 1,229 RDKit-bundled SMARTS) | 2,458,000 |
| Same matched atom sets | **2,458,000** |
| Mismatches / chematic errors / parse failures / RDKit capped | 0 / 0 / 0 / 0 |
| Summed match time, chematic vs RDKit | 4.1 s vs 11.6 s |

Both lanes meet the pre-registered pass criteria. Times are per-call
sums on one shared runner and exclude parsing; they are not a general speed
claim. Per-call rows are in [results/](results/) and the merged view in
[summary.json](results/summary.json). This holdout is now seen: a further
check needs a new selection.
