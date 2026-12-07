# Speed comparison

How fast is chematic on a defined chemistry workload? These measurements use
published Python packages and include the input and output checks described in
the linked record. They are measurements of specific versions and workloads,
not a ranking of every cheminformatics engine.

## One million molecules

These single-thread Python measurements use published chematic 1.3.1 on one
Apple M4 host. Each workload processes the same one million SMILES from a
pinned third-party ChEMBL 36 mirror. Values are median seconds, summed across
per-row timed intervals; file I/O, process startup and output comparison are
excluded. Lower is better.

| Workload | chematic 1.3.1 | RDKit | COSMolKit 0.6.5 |
|---|---:|---:|---:|
| Parse + TPSA | **6.020** | 57.138 (2025.09.3) | 53.911 |
| Parse + Morgan radius-2 fingerprint | **9.017** | 77.699 (2026.9.3) | 63.374 |
| Parse + 100 mixed SMARTS | **18.583** | 389.375 (2026.9.3) | 399.266 |

TPSA agrees within 1e-9, and atom counts agree, for every row. The normalized
fingerprint hashes agree for every row. For SMARTS, all 100 million Boolean
results and atom counts agree. These checks cover the measured outputs, not all
chemistry behavior. The SMARTS set includes a wildcard and produces 7,461,238
matching pairs; chematic evaluates the set in one call while the other
libraries call one precompiled query at a time. One COSMolKit run overlapped
with deletion of an inactive build directory on the shared host. Five blocks
were run for TPSA and fingerprints, and three for SMARTS. The published
records describe the exact operations, datasets, wheel hashes and limitations:
[TPSA](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md),
[Morgan](https://github.com/kent-tokyo/chematic/blob/9734db29c2503351575b63cca858533b34f29029/benchmarks/2026-12-08-million-morgan/README.md),
and [SMARTS](https://github.com/kent-tokyo/chematic/blob/4337baf542032861227776375cf8f7034041716d/benchmarks/2026-12-08-million-smarts/README.md).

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
M4 were 3.250 ms for chematic 1.3.1, 10.978 ms for RDKit 2026.09.3 and
40.528 ms for COSMolKit 0.6.5. Parsing, hydrogen addition and process startup
are excluded; API copying and initialization still differ. All three arms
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

| Operation | chematic 1.2.13 | RDKit 2026.9.3 | COSMolKit 0.6.5 |
|---|---:|---:|---:|
| TPSA | **8.16** | 169.7 | 124.0 |
| Labute ASA | **8.23** | 133.6 | 124.9 |
| QED | **192.9** | 1,259 | 1,309 |
| Ring count | **9.33** | 160.5 | 124.5 |
| Morgan fingerprint, radius 2 | **15.0** | 221.3 | 149.7 |
| Morgan fingerprint, radius 2, with chirality | **37.4** | 215.3 | 153.8 |
| Morgan fingerprint, radius 3 | **18.0** | 219.0 | 156.4 |
| MACCS fingerprint | **177.1** | 965.1 | 1,214 |

The record compares 1,000 rows of the pinned RDKit.js corpus on one Linux
x86-64 host, using CPython 3.13 and one thread. It uses 20 blocks of fresh
processes. All five package arms in that record agree on all 1,000 outputs
for all eight operations, exactly for fingerprints and within 1e-9 for
floating-point values. These results describe **1.2.13**, not the current
release. See the [full comparison and raw measurements](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-v1213-published-comparison.md)
for wheel hashes, timings, inputs and uncertainty.

## First call after parsing

Applications that reuse parsed molecules have a different cost profile.
The following numbers use the same packages and inputs, with parsing excluded.
Lower is better.

| Operation | chematic 1.2.13 | RDKit 2026.9.3 | COSMolKit 0.6.5 |
|---|---:|---:|---:|
| TPSA | 3.22 | 7.15 | **2.87** |
| Labute ASA | 3.23 | 5.23 | **2.09** |
| Ring count | 4.27 | **0.512** | 0.536 |
| Morgan fingerprint, radius 2, with chirality | 30.5 | 40.2 | **24.7** |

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
