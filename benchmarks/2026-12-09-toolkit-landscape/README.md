# Toolkit landscape on one million ChEMBL molecules (2026-12-10)

Same input, same GitHub-hosted Linux x86-64 runner, one fresh process per
toolkit, single thread unless marked. chematic is built from `main`; the other
toolkits are published packages.

- Full run: [Actions run 48528307282](https://github.com/kent-tokyo/chematic/actions/runs/48528307282),
  chematic from `main` after #1870 (before the canonical-SMILES fix #1874).
- Canonical SMILES re-run: [Actions run 48567073367](https://github.com/kent-tokyo/chematic/actions/runs/48567073367),
  `main` after #1874, five toolkits on one runner.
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
| similarity, 1M database, Tanimoto ≥ 0.7 | 100 queries | 20,148 | 251,587 | – | – | – | **13,770** | – | 0.68× (FPSim2) |
| similarity, 50k database | 100 queries | 1,032.79 | 11,109.15 | – | – | – | 1,046.76 | **494.47** | 0.48× (chemfp) |
| 3D: add H + embed + MMFF94 | 500 | **111,950** | 130,417 | 161,307 | – | – | – | – | 1.2× (RDKit) |
| ECFP4, 4 threads (batch APIs) | 1,000,000 | **10.01** | 169.52 | – | – | – | – | – | 17× (RDKit) |
| 8 SMARTS, 4 threads (batch / SubstructLibrary) | 8,000,000 matches | **1.77** | 46.32 | – | – | – | – | – | 26× (RDKit) |

chematic is the fastest of the measured toolkits in 14 of 16 operations. It is
slower in both similarity lanes. In the full run (before #1874) chematic
canonical SMILES averaged 1,765 µs per row because one phosphazene dendrimer
(row 557124, 18 symmetric `/C=X/` units) took 964 s; #1874 removed that case
and the re-run above replaces the row.

## Output agreement

- Substructure (single thread, 200k molecules): chematic, RDKit and Indigo hit
  counts identical for all 8 patterns; CDK differs on 1 pattern by 1, Open
  Babel on 3 patterns by 1-28 (aromaticity models).
- Substructure, 4 threads, 1M molecules: chematic and RDKit `SubstructLibrary`
  (trusted-SMILES holder) differ on 3 of 8 patterns by 1-5 hits; not yet
  investigated.
- Similarity: hit counts identical for chematic, RDKit, FPSim2 and chemfp on
  all 100 queries in both lanes.
- InChI: output digests differ between all toolkits (different InChI versions
  and refusals); the lane is a speed comparison, not an agreement check.
- Canonical SMILES, ECFP4, descriptors, standardization: spelling or model
  differs by design; these rows compare the same task, not identical output.
- 3D is not equivalent: chematic `rdkit_embed` + `rdkit_mmff_optimize`, RDKit
  ETKDGv3 + `MMFFOptimizeMolecule`, Open Babel `make3D`; no quality check.

## Known gaps and follow-ups

- Similarity: published x86-64 wheels are built without POPCNT. Building for
  x86-64-v2 makes the 50k lane 3.6× faster locally (PR #1885, pending).
- Canonical SMILES: the slowest remaining row is a carbosilane sialic-acid
  dendrimer (13.6 s), from symmetric tetrahedral centres that the search still
  pins.
- Peak RSS per process is recorded in the job log (`rss=`): chematic 5.9 GB
  after the 4-thread SMARTS lane over 1M molecules, RDKit 8.4 GB.
- One host only. GitHub runners differ between runs (chematic parse 3.7 µs on
  an earlier runner, 6.1 µs here), so compare toolkits within one run.
