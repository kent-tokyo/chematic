# MAP4, Layered and MACCS benchmarks

The benchmark compares the public Python methods with default arguments on the first 3,000 lines of each checked-in ChEMBL and NCI corpus. Each block runs the baseline and candidate in fresh processes, alternating their order. Parsing and each operation are timed separately; the report also gives parsing-inclusive timings and process peak RSS. Single-threaded execution is requested with `RAYON_NUM_THREADS=1`.

The baseline wheel was built from `3f4af1eaa`; `169957406` only adds benchmark documentation and scripts to that revision. The candidate wheel was built from the source in `dd1b702d4`. The harness verifies installed files against each wheel, and records wheel, corpus, and harness hashes. It checks parse outcomes, errors, and complete serialized outputs in every block. Speed ratios are paired per-block operation times; the reported 95% interval is a percentile bootstrap of the median of those ratios (10,000 resamples, seed 42).

Additional comparisons checked the full MACCS output on 5,000 ChEMBL and 4,998 successfully parsed NCI records, and all Layered result fields on 3,000 records from each corpus. A further 64 Layered cases compared flags, duplicate roots, linear paths, limits, errors, and output sizes; their output digest was `fe53f13a22163b655add8230e5379e95f32dc13578d5d9b5281cf3a19c10a8e8` for both wheels.

## Results

Times are operation-only medians for 3,000 input lines. The speedup is the median of paired ratios, with its bootstrap 95% interval in brackets; it is not a ratio of the displayed rounded medians.

| Corpus | Operation | Baseline ms | Candidate ms | Paired speedup (95% interval) |
| --- | --- | ---: | ---: | ---: |
| ChEMBL | MAP4 | 3271.0 | 1606.2 | 2.037 (2.036–2.038) |
| ChEMBL | Layered | 1349.1 | 576.7 | 2.353 (2.337–2.423) |
| ChEMBL | MACCS | 465.9 | 230.0 | 2.026 (2.021–2.030) |
| NCI | MAP4 | 1098.2 | 516.9 | 2.125 (2.124–2.126) |
| NCI | Layered | 514.1 | 231.9 | 2.216 (2.210–2.223) |
| NCI | MACCS | 277.7 | 120.9 | 2.297 (2.293–2.305) |

Parsing-inclusive baseline/candidate medians in milliseconds were respectively 3280.1/1615.4, 1357.8/585.1 and 474.8/238.8 on ChEMBL; 1102.9/521.6, 518.4/236.3 and 282.2/125.4 on NCI. Median whole-process peak RSS was 219.8/219.8 MiB on ChEMBL and 218.9/218.9 MiB on NCI. These are process-wide maxima, not per-operation allocation measurements. The complete raw blocks and exact digests are in `paired.json`; these results describe this host, build and fixed corpora rather than all workloads.
