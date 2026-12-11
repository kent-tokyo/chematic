# Speed comparison

**On one million ChEMBL molecules, chematic ran 100 SMARTS patterns about 21×
as fast as RDKit, generated Morgan fingerprints about 8.6× as fast and
calculated TPSA about 9.5× as fast.** Both packages agreed on every one of the
100 million match decisions.

These results cover the workloads measured on this page. They are not a
ranking of whole toolkits, and some workloads below favor another tool.

## One million molecules

We ran the published Python packages on one Apple M4 using one thread.
Each run parsed the same million SMILES from a pinned third-party ChEMBL 36
mirror. Times are medians of the total processing time across rows, excluding
file I/O, process startup and output verification.

| Workload including SMILES parsing | chematic 1.3.1 | RDKit (version) | Speed vs RDKit |
|---|---:|---:|---:|
| 100 mixed SMARTS | **18.583 s** | 389.375 s (2026.9.3) | **20.9×** |
| Morgan radius-2 fingerprint | **9.017 s** | 77.699 s (2026.9.3) | **8.6×** |
| TPSA | **6.020 s** | 57.138 s (2025.09.3) | **9.5×** |

For each run we divided the RDKit time by the chematic time. The last column
shows the median of those ratios across three runs for SMARTS and five each
for Morgan and TPSA.

**How we screened the molecules.** For each molecule, Python called
`chematic.SmartsSet.get_matches` once for the full set. With RDKit, Python
made one call per pattern. Both used precompiled
patterns. The timings therefore include the cost of those Python calls.
The set included a wildcard and produced 7,461,238 matching pairs. Other
patterns, match rates and APIs can change the timings.

**How we checked the outputs.** Atom counts agreed for every row. Both
packages also produced matching hashes for each normalized 2,048-bit Morgan
fingerprint and TPSA values within an absolute tolerance of 1e-9.

The following records include the inputs, package hashes, timings and reproduction steps.
[TPSA](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md),
[Morgan](https://github.com/kent-tokyo/chematic/blob/9734db29c2503351575b63cca858533b34f29029/benchmarks/2026-12-08-million-morgan/README.md),
and [SMARTS](https://github.com/kent-tokyo/chematic/blob/4337baf542032861227776375cf8f7034041716d/benchmarks/2026-12-08-million-smarts/README.md).

## Six toolkits on one runner

On one GitHub-hosted Linux x86-64 runner, with the same one million ChEMBL 36
molecules, chematic was the fastest of the measured toolkits in **14 of 16
operations**. Times are microseconds per row, single thread unless marked.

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
| Similarity, 1M database | 20,148 | **13,770 (FPSim2)** | 0.68× |
| Similarity, 50k database | 1,032.79 | **494.47 (chemfp)** | 0.48× |

Compared toolkits: RDKit 2026.09.3, Open Babel 3.2.1, Indigo 1.49.0, CDK
2.14.1, FPSim2 0.7.5 and chemfp 5.1 (50,000-row lane under its free licence).
chematic 1.3.4 was built from source. Canonical SMILES, fingerprints,
descriptors, standardization and 3D compare the same task, not identical
output; SMARTS and similarity hit counts were also compared. Similarity search
is slower in the published x86-64 wheels, which are built without POPCNT; from
the next release, x86-64 wheels and binaries target x86-64-v2 (hardware POPCNT),
and the similarity rows will be measured again with them. This
is one runner, not an overall ranking. See the
[toolkit landscape record](https://github.com/kent-tokyo/chematic/pull/1887) for sample sizes, agreement checks and runs.

## Repeated similarity searches

For ten fixed queries against one million fingerprints at a Tanimoto threshold
of 0.7, chematic 1.3.1 returned the same hit IDs as FPSim2 0.7.5 using RDKit
2026.9.3. Scores differed by at most 2.88e-8 for those results. On the same
Apple M4, across six alternating fresh-process pairs, the first-query median
was 13.984 ms for chematic and 420.505 ms for FPSim2; the median over the
remaining nine queries was 5.918 ms for chematic and **4.221 ms for FPSim2**.
This is a narrow workload where FPSim2 is faster after its first call. Index
construction and loading are different operations and excluded from query
timing. See the [similarity comparison](https://github.com/kent-tokyo/chematic/blob/5f3a95045e4e280c2ecb62488dba74e068bbd39b/benchmarks/2026-12-08-million-fpsim2/README.md)
for per-query times, setup costs and limits.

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

These are specific datasets and a single host, not a universal ranking. The
ten-query FPSim2 comparison above is not a substitute for independent
large-scale or multi-host evaluation.

## From SMILES to descriptor

The table shows median milliseconds for 1,000 molecules, including SMILES
parsing and one calculation per molecule. Lower is better.

| Operation | chematic 1.2.13 | RDKit 2026.9.3 |
|---|---:|---:|
| TPSA | **8.16** | 169.7 |
| Labute ASA | **8.23** | 133.6 |
| QED | **192.9** | 1,259 |
| Ring count | **9.33** | 160.5 |
| Morgan fingerprint, radius 2 | **15.0** | 221.3 |
| Morgan fingerprint, radius 2, with chirality | **37.4** | 215.3 |
| Morgan fingerprint, radius 3 | **18.0** | 219.0 |
| MACCS fingerprint | **177.1** | 965.1 |

The record compares 1,000 rows of the pinned RDKit.js corpus on one Linux
x86-64 host, using CPython 3.13 and one thread. It uses 20 blocks of fresh
processes. All package arms in that record agree on all 1,000 outputs
for all eight operations, exactly for fingerprints and within 1e-9 for
floating-point values. These results describe **1.2.13**, not the current
release. See the [full comparison and raw measurements](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-v1213-published-comparison.md)
for wheel hashes, timings, inputs and uncertainty.

## First call after parsing

Applications that reuse parsed molecules have a different cost profile.
The following numbers use the same packages and inputs, with parsing excluded.
Lower is better.

| Operation | chematic 1.2.13 | RDKit 2026.9.3 |
|---|---:|---:|
| TPSA | **3.22** | 7.15 |
| Labute ASA | **3.23** | 5.23 |
| Ring count | 4.27 | **0.512** |
| Morgan fingerprint, radius 2, with chirality | **30.5** | 40.2 |

Times are milliseconds per 1,000 molecules. Libraries may perform different
preparation at parse time, so this table and the parse-inclusive table answer
different questions. The [source record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-v1213-published-comparison.md)
also reports the other four operations and repeated-call results.

## More workloads

- [Substructure search, SMARTS sets, 3D and MCS](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-v1213-published-comparison.md)
  compares selected workloads and includes differences, unsupported operations,
  errors and timing distributions.
- [3D slow-tail comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-03-etkdg-parity.md)
  reports time and coordinate-quality outcomes for selected difficult molecules.
- [Benchmark records](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/README.md)
  contain the broader inventory, including newer source and release records.

See the [benchmark method](benchmark.md) for timed boundaries, output
comparison rules, raw-data requirements and how to reproduce the measurements.
