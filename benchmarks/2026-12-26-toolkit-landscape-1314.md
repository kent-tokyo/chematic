# Published chematic 1.3.14 and six other toolkits, 2026-12-26

The PyPI wheel of chematic 1.3.14 against RDKit, Open Babel, Indigo, CDK, FPSim2
and chemfp on one million ChEMBL 36 molecules. All toolkits ran one after another on
the same GitHub-hosted Linux x86-64 runner, each in a fresh process. It replaces
the 1.3.12 comparison of 2026-12-23, which remains in the `v1.3.14` tag.

## Result

chematic was the fastest in all 17 operations, by 1.23× to 57.6×.
This is one run on one host. Times are µs per row, single-threaded unless marked.

| Operation | Rows | chematic 1.3.14 | RDKit | Open Babel | Indigo | CDK | FPSim2 | chemfp | chematic vs next fastest |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Parse SMILES | 1,000,000 | **3.37** | 116.00 | 54.68 | 143.73 | 11.14 | – | – | 3.31× (CDK) |
| Canonical SMILES | 891,000–1,000,000 | **24.87** | 178.82 | 179.74 | 317.31 | 674.01* | – | – | 7.19× (RDKit) |
| InChI | 100,000 | **50.21** | 357.95 | 240.34 | 376.09 | 220.67 | – | – | 4.4× (CDK) |
| ECFP4 | 1,000,000 | **16.01** | 155.99 | 160.19 | – | 77.66 | – | – | 4.85× (CDK) |
| MW, logP, TPSA | 697,000–1,000,000 | **58.10** | 356.36 | 450.61 | 861.46* | 242.20 | – | – | 4.17× (CDK) |
| 8 SMARTS, pre-parsed molecules | 1,600,000 | **1.87** | 4.55 | 4.06 | 42.14 | 8.67 | – | – | 2.17× (Open Babel) |
| SDF read | 100,000 | **26.26** | 132.50 | 191.38 | 111.54 | 71.54 | – | – | 2.72× (CDK) |
| SDF write | 100,000 | **10.64** | 77.39 | 64.63 | 59.75 | 92.68 | – | – | 5.62× (Indigo) |
| Largest fragment + neutralize | 100,000 | **30.80** | 320.31 | – | – | – | – | – | 10.4× (RDKit) |
| Tautomer standardization | 20,000 | **355.20** | 20,472.56 | – | – | – | – | – | 57.6× (RDKit) |
| MCS, 10 s timeout, own defaults | 200 | **1,114,289.33** | 1,470,180.20 | – | – | – | – | – | 1.32× (RDKit) |
| MCS, 10 s timeout, RDKit settings | 200 | **1,116,905.25** | 1,471,526.93 | – | – | – | – | – | 1.32× (RDKit) |
| Similarity, 1M database | 100 | **649.30** | 191,454.36 | – | – | – | 25,067.07 | – | 38.6× (FPSim2) |
| Similarity, 50k database | 100 | **51.15** | 5,867.52 | – | – | – | 1,077.70 | 518.72 | 10.1× (chemfp) |
| 3D: add H, embed, MMFF94 | 500 | **73,305.79** | 90,519.61 | 110,028.64 | – | – | – | – | 1.23× (RDKit) |
| ECFP4, 4 threads | 1,000,000 | **6.66** | 128.72 | – | – | – | – | – | 19.3× (RDKit) |
| 8 SMARTS, 4 threads | 8,000,000 | **1.11** | 33.95 | – | – | – | – | – | 30.7× (RDKit) |

`*` marks an operation stopped at its 600 s budget. Its rows are a random sample.

The host differs from the 1.3.12 run, so times and ratios of the two records
do not show a change between releases. The
[published-wheel record](2026-12-26-wheel-1314/README.md) compares releases on one host.

## Output checks

- **SMARTS.** Hit counts for the 8 patterns are identical for chematic and RDKit on
  200,000 molecules. Open Babel differs on 3 patterns, Indigo and CDK on 1 each. With
  4 threads on one million molecules, chematic reports 9 extra hits and misses none.
  In the 1.3.12 run these came from records that RDKit refuses to parse.
- **Similarity.** Hit counts are identical for all toolkits on all 100 queries.
- **MCS with RDKit's settings.** chematic finished 180 of 200 pairs and RDKit 174. On
  the 174 pairs both finished, all sizes are identical, and chematic took 3.13 s
  against 25.44 s (8.1×).
- **Same task, different output.** Canonical SMILES, ECFP4, descriptors,
  standardization, SDF and InChI were timed without requiring identical output.
- **3D is not equivalent** across toolkits, and its quality was not checked. chematic and
  RDKit each failed on 5 of the 500 molecules.

RDKit refused 6 of the million SMILES. Indigo failed on 760 canonical SMILES, 51
InChI and 21,392 descriptor rows. chematic failed on none of these.

Peak memory after the 4-thread SMARTS lane was 5.0 GB for chematic. RDKit's process had
already reached 8.5 GB.

## Inputs and reproduction

- [Actions run 51860890211](https://github.com/kent-tokyo/chematic/actions/runs/51860890211) at commit
  `2bd1b262`, workflow [`toolkit-landscape.yml`](../.github/workflows/toolkit-landscape.yml) with
  `published_chematic_version=1.3.14`. The run's `toolkit-landscape` artifact holds
  the raw JSON and CPU details; this record was written from the job log.
- ChEMBL 36 sample of 1,000,000 rows, seed 20261209, SHA-256
  `cc930e48a5250ed8e24dc22aeab7fe64db5157118ff5e301fe0836a8840375b6`; 100,000 SDF
  records with 2D coordinates, SHA-256
  `b3d82e863f625fcb55f610c879db08a443b540d49e9b1d874677dbdf01f47ed8`.
- MCS uses 200 consecutive pairs. Similarity uses 100 queries, Morgan radius 2,
  2,048 bits, Tanimoto ≥ 0.7, without index construction.
- chematic wheel (cp312, manylinux x86-64) SHA-256
  `535b4315168219fb4e3c33daf2d5fc71b79e12b998757f698f7338bc43a6bb23`.
- CPython 3.12.16, RDKit 2026.09.3, Open Babel 3.2.1, Indigo 1.49.0, CDK 2.14.1,
  FPSim2 0.7.5, chemfp 5.2 (free licence, limited to 50,000 rows).
