# Random access to molecule suppliers

Baseline `e677c1d885eb4869c85af5961be01393f09f7525`, candidate `bf8e6a28e`, CPython 3.12.13, macOS 27.0.1 arm64. Both are release builds. Baseline wheel SHA-256 `3e0f002cfc226e1ffd48a8cdfe90e171095d46f5313afbc9736b3ece05d73170`. Candidate wheel SHA-256 `c72cff6d9bae78230d9ab827be5fe1077550ffdde85e710b29e16d46ad6018e5`.

Each dataset contains the first 512 or 4096 valid structures of the ChEMBL or NCI fixture, written in each format before timing. Random access creates a fresh supplier, then retrieves 16 positions selected with seed 42. Index creation is included. The whole sequential scan is measured separately before random access, with garbage collection before each timed sample. Each process takes the median of three samples. Twenty fresh-process pairs alternate build order. Speedups are medians of paired baseline/candidate ratios, with 10,000 bootstrap resamples for 95% intervals. Every pair compares all returned canonical SMILES. The test suite separately checks names, properties, malformed records and replacement. Raw per-pair timings are in `paired.json`.

Run with `python scripts/benchmarks/bench_supplier_paired.py BASELINE_SITE CANDIDATE_SITE --blocks 20 --output paired.json`. The site directories contain the extracted release wheels. Input fixture SHA-256 values are `1c47371dcbe37f4e0a141bf545b72bf238de2761fa3894fa251a552d84728d3e` (ChEMBL) and `1d9fa413f33c4d2e2f2da9742cdbd7ce8f39d33b0b9fd78ce012a0b7f24e031d` (NCI).

| Dataset | Records | Format | Random speedup | 95% interval | Sequential speedup |
| --- | ---: | --- | ---: | ---: | ---: |
| CHEMBL | 512 | SDF | 16.28x | 16.16–16.39x | 1.008x |
| CHEMBL | 512 | SMI | 12.50x | 12.39–12.64x | 1.015x |
| CHEMBL | 512 | TDT | 7.99x | 7.95–8.03x | 0.985x |
| NCI | 512 | SDF | 16.65x | 16.57–16.88x | 1.030x |
| NCI | 512 | SMI | 8.22x | 8.16–8.30x | 1.042x |
| NCI | 512 | TDT | 5.12x | 5.11–5.18x | 0.987x |
| CHEMBL | 4096 | SDF | 21.73x | 21.67–21.85x | 1.005x |
| CHEMBL | 4096 | SMI | 26.41x | 26.12–26.55x | 1.018x |
| CHEMBL | 4096 | TDT | 12.01x | 11.95–12.10x | 0.995x |
| NCI | 4096 | SDF | 21.84x | 21.74–22.01x | 1.003x |
| NCI | 4096 | SMI | 16.47x | 16.39–16.66x | 1.034x |
| NCI | 4096 | TDT | 7.45x | 7.38–7.48x | 0.991x |

All 95% lower bounds for random access exceed 3x. The smallest sequential median ratio is above 0.9524, corresponding to less than 5% longer time. Results apply to these inputs and host.

A separate single-process peak-RSS observation on 4096 ChEMBL records, reading item 3000, showed baseline/candidate increases of 0.78/0.53 MiB for SDF, 1.28/0.61 MiB for SMILES and 1.19/0.55 MiB for TDT. These are high-water mark differences, which can be affected by allocator behavior and are not precise index sizes. No molecular graph cache is retained by the index.
