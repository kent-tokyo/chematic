# Speed comparison

## One million molecules

**chematic 1.3.12 screened one million ChEMBL molecules against 100 SMARTS patterns in 22.4 seconds. All 100 million decisions agreed with RDKit.**

| One million ChEMBL 36 SMILES, including parsing | chematic 1.3.12 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 22.38 s | 727.10 s | 32.5× |
| Morgan fingerprint (radius 2, 2,048 bits) | 13.12 s | 148.15 s | 11.3× |
| TPSA | 8.19 s | 119.35 s | 14.6× |

Each cell is the median of three runs of a published Python wheel on one
GitHub-hosted Linux machine (AMD EPYC 9V74) using one thread. Times include
SMILES parsing and exclude process startup, file I/O and output comparison.
The [measurement record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-23-wheel-1312/README.md) has every run.

- **SMARTS.** Both packages precompiled the same 29 general patterns and
  71 PAINS patterns. Python called `SmartsSet.get_matches` once per molecule
  and RDKit’s `HasSubstructMatch` once per pattern.
- **Morgan.** Every fingerprint is identical.
- **TPSA.** All values agreed within an absolute tolerance of 1e-9.

Both packages processed all rows and returned the same atom counts.

On an Apple M4, one run of the 1.3.5 wheels on the same input took 14.05 s for
SMARTS, 7.69 s for Morgan and 4.86 s for TPSA, against 402.17 s, 78.09 s and
62.88 s for RDKit ([record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-13-wheel-135/README.md)).
The hosts differ, so the two sets of times do not show a change between releases.

## Six toolkits on Linux

This separate comparison used chematic 1.3.4 source builds on GitHub-hosted
Linux x86-64 runners. The table combines the original run with reruns for
canonical SMILES and similarity. Each row compares tools on the same runner.
The corpus was sampled from ChEMBL 36 with seed 20261209. Sample sizes range
from 100 similarity queries to one million SMILES. Times are microseconds
per operation, single-threaded unless marked.

| Operation | chematic | Next fastest | Speed vs next fastest |
|---|---:|---:|---:|
| Parse SMILES | **6.08** | 15.31 (CDK) | 2.5× |
| Canonical SMILES | **51.72** | 254.53 (RDKit) | 4.9× |
| InChI | **74.34** | 319.44 (CDK) | 4.3× |
| ECFP4 | **23.38** | 92.95 (CDK) | 4.0× |
| MW, logP, TPSA | **80.29** | 331.55 (CDK) | 4.1× |
| 8 SMARTS, pre-parsed molecules | **2.47** | 4.91 (Open Babel) | 2.0× |
| SDF read | **37.05** | 101.32 (CDK) | 2.7× |
| SDF write | **12.59** | 94.70 (Indigo) | 7.5× |
| Largest fragment + neutralize | **46.73** | 448.06 (RDKit) | 9.6× |
| Tautomer standardization | **551.64** | 26,279.08 (RDKit) | 48× |
| MCS, 10 s timeout | **108,060** | 1,491,220 (RDKit) | 14× |
| 3D: add H, embed, MMFF94 | **111,950** | 130,417 (RDKit) | 1.2× |
| ECFP4, 4 threads | **10.01** | 169.52 (RDKit) | 17× |
| 8 SMARTS, 4 threads | **1.77** | 46.32 (RDKit `SubstructLibrary`) | 26× |
| Similarity, 1M database | **16,824** | 20,910 (FPSim2) | 1.24× |
| Similarity, 50k database | **468.37** | 551.01 (chemfp) | 1.18× |

Compared toolkits: RDKit 2026.09.3, Open Babel 3.2.1, Indigo 1.49.0, CDK
2.14.1, FPSim2 0.7.5 and chemfp 5.1 (50,000-row lane under its free licence).
Several operations compare the same task with different output conventions.
The [toolkit landscape record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-09-toolkit-landscape/README.md) gives sample sizes, output checks
and the separate runs. The similarity rerun enabled hardware POPCNT.

### Published 1.3.5 wheel on Linux

On another Linux host, 100 queries averaged 7.744 ms against one million
fingerprints and 0.335 ms against 50,000. These times exclude index
construction (Morgan radius 2, 2,048 bits, Tanimoto ≥ 0.7). The
[wheel pilot](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-09-toolkit-landscape/README.md#published-wheel-pilot-2026-12-12)
has no matching FPSim2 or chemfp measurement on that host.

## Similarity search at 1 and 10 million rows

Median time per query on one thread, for 20 queries against PubChem Morgan
fingerprints (radius 2, 2,048 bits) on a hosted Linux runner. chematic was
built from source after 1.3.11. All three tools returned the same hits.

| Database | Tanimoto threshold | chematic | FPSim2 0.7.5 | RDKit 2026.09.3 |
|---|---:|---:|---:|---:|
| 1 million | 0.3 | **32.70 ms** | 42.92 ms | 199.83 ms |
| 1 million | 0.7 | **1.62 ms** | 26.51 ms | 187.76 ms |
| 10 million | 0.3 | **173.55 ms** | 221.32 ms | 2,607 ms |
| 10 million | 0.7 | **10.83 ms** | 161.83 ms | 2,552 ms |

At 10 million rows, building the index took 104 s for chematic and 2,378 s for
FPSim2, and the first answer took 6.6 s for both. The chematic index file is
larger (1.64 GB against 1.31 GB) and its peak memory slightly higher (3.37 GiB
against 3.29 GiB). The [record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-22-portable-search-and-torsions.md)
also covers top-10 search. An [earlier run](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-17-search-scale/README.md)
has six thresholds and up to four threads.

With the published 1.3.1 wheel on an Apple M4, FPSim2 was faster on repeated
queries (4.221 ms against 5.918 ms at threshold 0.7). That
[comparison](https://github.com/kent-tokyo/chematic/blob/5f3a95045e4e280c2ecb62488dba74e068bbd39b/benchmarks/2026-12-08-million-fpsim2/README.md)
has not been repeated on macOS with a newer version.

## 3D generation and optimization

For 55 selected bridged, cage, small-ring, macrocycle and drug-like molecules,
a prepared-molecule test measured one 3D embedding and up to 200 MMFF94
iterations per molecule. Median times across three rotating blocks on the Apple
M4 were 3.250 ms for chematic 1.3.1 and 10.978 ms for RDKit 2026.09.3. Parsing, hydrogen addition and process startup
are excluded; API copying and initialization still differ. Both arms
generated all 55 conformers with no detected inversion of assigned stereo
labels, but ten optimizations per arm did not converge. Equal seeds do not
guarantee equivalent conformers. The [3D record](https://github.com/kent-tokyo/chematic/blob/582c4b16788933604f76de08523af917227f0adb/benchmarks/2026-12-08-3d-prepared-mmff/README.md)
contains the protocol, raw outcomes and energy differences.

These results describe the named datasets and hosts. They are not a universal
ranking.

## From SMILES to descriptor

The table shows median milliseconds for 1,000 molecules, including SMILES
parsing and one calculation per molecule. Lower is better.

| Operation | chematic 1.3.12 | RDKit 2026.9.3 |
|---|---:|---:|
| TPSA | **4.14** | 88.1 |
| Labute ASA | **4.26** | 86.5 |
| QED | **116** | 761 |
| Ring count | **4.82** | 85.4 |
| Morgan fingerprint, radius 2 | **8.75** | 109 |
| Morgan fingerprint, radius 2, with chirality | **21.8** | 110 |
| Morgan fingerprint, radius 3 | **10.9** | 117 |
| MACCS fingerprint | **111** | 618 |

The record compares 1,000 rows of the pinned RDKit.js corpus on one Linux
x86-64 host, using CPython 3.13 and one thread. It uses 20 blocks of fresh
processes. All package arms in that record agree on all 1,000 outputs
for all eight operations, exactly for fingerprints and within 1e-9 for
floating-point values. See the [full comparison and raw measurements](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-23-wheel-1312/README.md)
for wheel hashes, timings, inputs and uncertainty.

## First call after parsing

Applications that reuse parsed molecules have a different cost profile.
The following numbers use the same packages and inputs, with parsing excluded.
Lower is better.

| Operation | chematic 1.3.12 | RDKit 2026.9.3 |
|---|---:|---:|
| TPSA | **2.07** | 5.28 |
| Labute ASA | **1.98** | 3.94 |
| Ring count | 2.91 | **0.43** |
| Morgan fingerprint, radius 2, with chirality | **19.0** | 26.8 |

Times are milliseconds per 1,000 molecules. Libraries may perform different
preparation at parse time, so this table and the parse-inclusive table answer
different questions. The [source record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-23-wheel-1312/README.md)
also reports the other four operations and repeated-call results.

## More workloads

- [Substructure search, SMARTS sets, 3D and MCS](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-23-wheel-1312/README.md)
  compares selected workloads and includes differences, unsupported operations,
  errors and timing distributions.
- [3D slow-tail comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-03-etkdg-parity.md)
  reports time and coordinate-quality outcomes for selected difficult molecules.
- [Benchmark records](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/README.md)
  contain the broader inventory, including newer source and release records.

See the [benchmark method](benchmark.md) for timed boundaries, output
comparison rules, raw-data requirements and how to reproduce the measurements.
