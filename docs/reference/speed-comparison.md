# Speed comparison

How fast is chematic on a defined chemistry workload? These measurements use
published Python packages and include the input and output checks described in
the linked record. They are measurements of specific versions and workloads,
not a ranking of every cheminformatics engine.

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
