# Diversity and Böttcher benchmarks

Compare the CPython APIs built from baseline `881cec5b2` and candidate `f56ec06de` using the first 512 SMILES from each corpus for `maxmin_picks(..., 64)` and `butina_cluster(..., 0.65)`, and the first 3,000 for `bottcher_complexity`. The diversity timings include SMILES parsing. Böttcher timings cover the property on already parsed molecules, with separate parsing-inclusive medians. Every run checks parsing outcomes and complete serialized output, and uses a fresh process with `RAYON_NUM_THREADS=1`.

Twenty baseline/candidate pairs alternate execution order. The speedup is the median of the paired ratios, with a percentile bootstrap 95% interval from 10,000 resamples using seed 42. `paired.json` records each block, corpus and wheel hashes, runtime, parse-inclusive timing, process peak RSS and output digests. The harness verifies installed package files against the supplied wheels.

Separately, complete Böttcher per-atom outputs and errors were compared for the first 3,000 inputs of each corpus against the baseline, including exact hexadecimal floating point values. The diversity ordering test covers ties, duplicate and invalid SMILES, empty inputs and requested counts beyond the valid input size.

## Results

Operation times are medians in milliseconds. Speedups are medians of paired ratios, with percentile bootstrap 95% intervals.

| Corpus | Operation | Baseline ms | Candidate ms | Speedup (95% interval) |
| --- | --- | ---: | ---: | ---: |
| ChEMBL | MaxMin | 3280.79 | 22.32 | 147.077 (145.858–151.303) |
| ChEMBL | Butina | 732.40 | 12.80 | 57.100 (56.049–61.684) |
| ChEMBL | Böttcher | 298.16 | 134.69 | 2.237 (2.219–2.265) |
| NCI | MaxMin | 1506.16 | 16.20 | 92.359 (89.528–95.259) |
| NCI | Butina | 369.58 | 6.45 | 56.961 (55.121–57.543) |
| NCI | Böttcher | 124.22 | 61.32 | 2.046 (2.015–2.101) |

Böttcher parsing-inclusive baseline/candidate medians were 312.92/149.35 ms on ChEMBL and 131.66/68.55 ms on NCI. Median process peak RSS was 62.06/62.68 MiB on ChEMBL and 53.20/53.70 MiB on NCI. RSS covers the entire worker, not an individual operation. These measurements describe the recorded host, build and fixed workloads.
