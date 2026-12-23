# Published chematic 1.3.12 and six other toolkits, 2026-12-23

The PyPI wheel of chematic 1.3.12 against RDKit, Open Babel, Indigo, CDK, FPSim2
and chemfp on one million ChEMBL 36 molecules. All toolkits ran one after another on
the same GitHub-hosted Linux x86-64 runner, each in a fresh process.

## Result

chematic was the fastest in all 17 operations, by 1.17× to 45×.
This is one run on one host. Times are µs per row, single-threaded unless marked.

| Operation | Rows | chematic 1.3.12 | RDKit | Open Babel | Indigo | CDK | FPSim2 | chemfp | chematic vs next fastest |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Parse SMILES | 1,000,000 | **4.62** | 161.39 | 76.30 | 206.61 | 15.75 | – | – | 3.4× (CDK) |
| Canonical SMILES | 1,000,000 | **32.70** | 251.32 | 258.92 | 465.90 | 541.02 | – | – | 7.7× (RDKit) |
| InChI | 100,000 | **77.42** | 472.64 | 349.26 | 543.78 | 314.20 | – | – | 4.1× (CDK) |
| ECFP4 | 1,000,000 | **20.78** | 214.37 | 243.16 | – | 94.16 | – | – | 4.5× (CDK) |
| MW, logP, TPSA | 476,000–1,000,000 | **78.32** | 522.54 | 679.59* | 1,261.99* | 337.01 | – | – | 4.3× (CDK) |
| 8 SMARTS, pre-parsed molecules | 1,600,000 | **2.39** | 6.79 | 4.93 | 59.99 | 8.89 | – | – | 2.1× (Open Babel) |
| SDF read | 100,000 | **34.41** | 174.55 | 252.44 | 171.34 | 102.51 | – | – | 3.0× (CDK) |
| SDF write | 100,000 | **15.99** | 108.39 | 151.58 | 90.78 | 134.50 | – | – | 5.7× (Indigo) |
| Largest fragment + neutralize | 100,000 | **40.38** | 446.72 | – | – | – | – | – | 11.1× (RDKit) |
| Tautomer standardization | 20,000 | **575.87** | 26,145.84 | – | – | – | – | – | 45× (RDKit) |
| MCS, 10 s timeout, own defaults | 200 | **1,203,510.41** | 1,489,568.32 | – | – | – | – | – | 1.24× (RDKit) |
| MCS, 10 s timeout, RDKit settings | 200 | **1,207,580.21** | 1,490,606.11 | – | – | – | – | – | 1.23× (RDKit) |
| Similarity, 1M database | 100 | **682.92** | 262,717.98 | – | – | – | 13,538.81 | – | 19.8× (FPSim2) |
| Similarity, 50k database | 100 | **85.38** | 10,285.81 | – | – | – | 1,041.80 | 508.25 | 6.0× (chemfp) |
| 3D: add H, embed, MMFF94 | 500 | **110,900.96** | 130,004.20 | 159,807.60 | – | – | – | – | 1.17× (RDKit) |
| ECFP4, 4 threads | 1,000,000 | **8.96** | 167.26 | – | – | – | – | – | 18.7× (RDKit) |
| 8 SMARTS, 4 threads | 8,000,000 | **1.56** | 46.80 | – | – | – | – | – | 30× (RDKit) |

`*` marks an operation stopped at its 600 s budget. Its rows are a random sample.

## Changes since the earlier comparison

The [comparison of 2026-12-10](2026-12-09-toolkit-landscape/README.md) used source
builds of 1.3.4 and combined several runs. Hosts differ, so compare ratios, not times.

- **Similarity search leads by more.** On one million fingerprints chematic is 20× faster
  than FPSim2, up from 1.24×. On 50,000 it is 6.0× faster than chemfp, up from 1.18×.
- **The MCS lead with each toolkit's defaults fell from 14× to 1.24×.** The older
  version gave up early on hard pairs. Since #1948 chematic searches until the
  time limit, as RDKit does, and finds more answers.

## Output checks

- **SMARTS.** Hit counts for the 8 patterns are identical for chematic and RDKit on
  200,000 molecules. Open Babel differs on 3 patterns, Indigo and CDK on 1 each. With
  4 threads on one million molecules, chematic reports 9 extra hits. They come from 5
  records that RDKit refuses to parse.
- **Similarity.** Hit counts are identical for all toolkits on all 100 queries.
- **MCS with RDKit's settings.** chematic finished 180 of 200 pairs and RDKit 174. On
  the 174 pairs both finished, all sizes are identical, and chematic took 5.19 s against 31.60 s (6.1×).
- **Same task, different output.** Canonical SMILES, ECFP4, descriptors,
  standardization, SDF and InChI were timed without requiring identical output.
- **3D is not equivalent** across toolkits, and its quality was not checked. chematic and
  RDKit each failed on 5 of the 500 molecules.

RDKit refused 6 of the million SMILES. Indigo failed on 760 canonical SMILES, 51
InChI and 14,398 descriptor rows. chematic failed on none of these.

Peak memory after the 4-thread SMARTS lane was 5.0 GB for chematic and 8.5 GB for RDKit.

## Inputs and reproduction

- [Actions run 51262352625](https://github.com/kent-tokyo/chematic/actions/runs/51262352625) at commit
  `70c446b5`, workflow [`toolkit-landscape.yml`](../.github/workflows/toolkit-landscape.yml) with
  `published_chematic_version=1.3.12`. The run's `toolkit-landscape` artifact holds
  the raw JSON and CPU details; this record was written from the job log.
- ChEMBL 36 `chembl_36_chemreps.txt.gz`, SHA-256
  `f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4`. Sample of
  1,000,000 rows, seed 20261209, SHA-256
  `cc930e48a5250ed8e24dc22aeab7fe64db5157118ff5e301fe0836a8840375b6`.
- SDF lanes use 100,000 records with 2D coordinates. MCS uses 200 consecutive pairs.
  Similarity uses 100 queries, Morgan radius 2, 2,048 bits, Tanimoto ≥ 0.7, without index construction.
- chematic wheel (cp312, manylinux x86-64) SHA-256
  `281824785f5bb7d7a4976ebd0e1260c8fc969bf3588503de572e1936e39fe493`.
- CPython 3.12.16, RDKit 2026.09.3, Open Babel 3.2.1, Indigo 1.49.0, CDK 2.14.1,
  FPSim2 0.7.5, chemfp 5.2 (free licence, limited to 50,000 rows).
