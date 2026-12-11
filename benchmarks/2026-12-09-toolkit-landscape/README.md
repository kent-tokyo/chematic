# Toolkit landscape on one million ChEMBL molecules (2026-12-10)

Same input, same GitHub-hosted Linux x86-64 runner, one fresh process per
toolkit, single thread unless marked. chematic is built from `main`; the other
toolkits are published packages.

- Full run: [Actions run 48528307282](https://github.com/kent-tokyo/chematic/actions/runs/48528307282),
  chematic from `main` after #1870 (before the canonical-SMILES fix #1874).
- Canonical SMILES re-run: [Actions run 48567073367](https://github.com/kent-tokyo/chematic/actions/runs/48567073367),
  `main` after #1874, five toolkits on one runner.
- Similarity re-run: [Actions run 48665504897](https://github.com/kent-tokyo/chematic/actions/runs/48665504897),
  `main` after #1885 (x86-64-v2 build, hardware POPCNT); chematic, RDKit,
  FPSim2 and chemfp on one runner.
- SMARTS row-level diff and aligned MCS: [Actions run 48666109008](https://github.com/kent-tokyo/chematic/actions/runs/48666109008)
  (#1905), chematic and RDKit on one runner.
- Harness: [`scripts/benchmarks/bench_toolkit_landscape.py`](../../scripts/benchmarks/bench_toolkit_landscape.py),
  workflow [`toolkit-landscape.yml`](../../.github/workflows/toolkit-landscape.yml).
- Input: ChEMBL 36 `chembl_36_chemreps.txt.gz` (EBI), deterministic sample of
  1,000,000 rows (seed 20261209). SDF lanes use 100,000 records with RDKit 2D
  coordinates; MCS uses 200 consecutive pairs; similarity uses 100 queries.
- Versions: chematic 1.3.4 (source build), RDKit 2026.09.3, Open Babel 3.2.1
  (PyPI `openbabel`), Indigo 1.49.0, CDK 2.14.1 (JPype, jar SHA-256 pinned),
  FPSim2 0.7.5, chemfp 5.1 (free base licence, so its lane is 50,000 rows).
- Per-operation budget 600 s; `*` marks an operation stopped at the budget
  (the rows done are a random sample).

## Results (µs per row, lower is better)

| operation | rows | chematic | RDKit | Open Babel | Indigo | CDK | FPSim2 | chemfp | chematic vs next fastest |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| parse | 1,000,000 | **6.08** | 161.55 | 76.44 | 207.99 | 15.31 | – | – | 2.5× (CDK) |
| canonical SMILES (re-run, after #1874) | 1,000,000 | **51.72** | 254.53 | 262.66 | 464.13 | 547.37 | – | – | 4.9× (RDKit) |
| InChI | 100,000 | **74.34** | 474.41 | 353.69 | 538.32 | 319.44 | – | – | 4.3× (CDK) |
| ECFP4 | 1,000,000 | **23.38** | 215.19 | 244.99 | – | 92.95 | – | – | 4.0× (CDK) |
| descriptors (MW, logP, TPSA) | 1,000,000 | **80.29** | 525.09 | 669.38* | 1,250.95* | 331.55 | – | – | 4.1× (CDK) |
| substructure, 8 SMARTS, pre-parsed | 1,600,000 matches | **2.47** | 6.91 | 4.91 | 60.03 | 9.34 | – | – | 2.0× (Open Babel) |
| SDF read | 100,000 | **37.05** | 175.85 | 254.83 | 171.78 | 101.32 | – | – | 2.7× (CDK) |
| SDF write | 100,000 | **12.59** | 110.34 | 151.27 | 94.70 | 131.72 | – | – | 7.5× (Indigo) |
| standardize (largest fragment + neutralize) | 100,000 | **46.73** | 448.06 | – | – | – | – | – | 9.6× (RDKit) |
| tautomer standardize | 20,000 | **551.64** | 26,279.08 | – | – | – | – | – | 48× (RDKit) |
| MCS, 10 s timeout | 200 pairs | **108,060** | 1,491,220 | – | – | – | – | – | 14× (RDKit) |
| similarity, 1M database, Tanimoto ≥ 0.7 (re-run, after #1885) | 100 queries | **16,824** | 209,792 | – | – | – | 20,910 | – | 1.24× (FPSim2) |
| similarity, 50k database (re-run, after #1885) | 100 queries | **468.37** | 9,866.14 | – | – | – | 1,233.89 | 551.01 | 1.18× (chemfp) |
| 3D: add H + embed + MMFF94 | 500 | **111,950** | 130,417 | 161,307 | – | – | – | – | 1.2× (RDKit) |
| ECFP4, 4 threads (batch APIs) | 1,000,000 | **10.01** | 169.52 | – | – | – | – | – | 17× (RDKit) |
| 8 SMARTS, 4 threads (batch / SubstructLibrary) | 8,000,000 matches | **1.77** | 46.32 | – | – | – | – | – | 26× (RDKit) |

chematic is the fastest of the measured toolkits in all 16 operations. The
two similarity rows come from the re-run after #1885: before it, published
x86-64 builds had no hardware POPCNT and chematic was slower than FPSim2
(20,148 vs 13,770 µs) and chemfp (1,032.79 vs 494.47 µs). In the full run (before #1874) chematic
canonical SMILES averaged 1,765 µs per row because one phosphazene dendrimer
(row 557124, 18 symmetric `/C=X/` units) took 964 s; #1874 removed that case
and the re-run above replaces the row.

## Output agreement

- Substructure (single thread, 200k molecules): chematic, RDKit and Indigo hit
  counts identical for all 8 patterns; CDK differs on 1 pattern by 1, Open
  Babel on 3 patterns by 1-28 (aromaticity models).
- Substructure, 4 threads, 1M molecules: every row RDKit reports is also
  reported by chematic. chematic has 5, 3 and 1 extra rows on `c1ccccc1`,
  `[#7;R]` and `[NX3;H2,H1;!$(NC=O)]`; all come from 5 molecules RDKit's
  parser refuses (four hexafluorophosphate salts written `F[PH](F)(F)(F)(F)F`
  and one `C[Ar]` record), so they never enter the RDKit library. On
  molecules both toolkits accept, the hit rows are identical.
- MCS with aligned settings (`mcs_aligned`, same 200 pairs, RDKit `FindMCS`
  defaults on both sides: element and bond-order compare, bonds-first, 10 s):
  chematic finished 171 pairs, RDKit 174. On the 171 pairs both finished, MCS
  atom and bond counts are identical for all 171, and chematic took 2.23 s
  against RDKit's 15.87 s (7.1×). On 3 pairs chematic stopped after
  0.25-0.28 s without a result while RDKit finished in 1.3-6.3 s; the other
  26 pairs reached the 10 s limit in both. The `MCS, 10 s timeout` row above
  uses each toolkit's own defaults and is not an output comparison.
- Similarity: hit counts identical for chematic, RDKit, FPSim2 and chemfp on
  all 100 queries in both lanes.
- InChI: output digests differ between all toolkits (different InChI versions
  and refusals); the lane is a speed comparison, not an agreement check.
- Canonical SMILES, ECFP4, descriptors, standardization: spelling or model
  differs by design; these rows compare the same task, not identical output.
- 3D is not equivalent: chematic `rdkit_embed` + `rdkit_mmff_optimize`, RDKit
  ETKDGv3 + `MMFFOptimizeMolecule`, Open Babel `make3D`; no quality check.

## Known gaps and follow-ups

- Similarity: fixed by building x86-64 for x86-64-v2 (#1885); the speedup
  reaches users with the next release's wheels.
- MCS: 3 pairs where chematic stops early without a result under the aligned
  settings (above).
- Canonical SMILES: the slowest remaining row is a carbosilane sialic-acid
  dendrimer (13.6 s), from symmetric tetrahedral centres that the search still
  pins.
- Peak RSS per process is recorded in the job log (`rss=`): chematic 5.9 GB
  after the 4-thread SMARTS lane over 1M molecules, RDKit 8.4 GB.
- One host only. GitHub runners differ between runs (chematic parse 3.7 µs on
  an earlier runner, 6.1 µs here), so compare toolkits within one run.
