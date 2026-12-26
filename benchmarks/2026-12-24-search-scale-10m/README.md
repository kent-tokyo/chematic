# Similarity search at 1M and 10M rows (2026-12-24)

Source build of commit `80071a1f` (the head of PR #2475), FPSim2 0.7.5 and
RDKit 2026.09.3 on a GitHub-hosted Linux runner with 4 vCPUs
([run](https://github.com/kent-tokyo/chematic/actions/runs/51538000748),
[workflow](../../.github/workflows/search-scale.yml),
[script](../../scripts/benchmarks/bench_search_scale.py)). Database: the first
readable rows of PubChem CID-SMILES, 2,048-bit Morgan radius 2, 20 queries from
outside the database. Every hit list was checked against an exact
integer-popcount referee. The chematic version string in the log is 1.3.13
because the workspace had not been bumped yet.

Runner speed varies between runs, so compare tools within one run only. 8 and 16
threads were not measured.

## 1,000,000 rows

| Arm | Version | Index build s | Index file MB | First answer s | Peak RSS GiB | 0.3 med/p95 ms | 0.5 med/p95 ms | 0.7 med/p95 ms | 0.9 med/p95 ms | 0.99 med/p95 ms | 1.0 med/p95 ms | Hit-ID diffs vs exact |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic | 1.3.13 | 7.8 | 91 | 0.93 | 0.31 | 12.50 / 13.85 | 10.73 / 12.04 | 0.71 / 0.87 | 0.24 / 0.37 | 0.05 / 0.08 | 0.03 / 0.07 | 0 |
| fpsim2 | 0.7.5 | 159.1 | 115 | 1.31 | 0.36 | 22.39 / 29.31 | 19.54 / 21.50 | 13.78 / 16.16 | 4.45 / 6.52 | 0.78 / 1.09 | 0.78 / 1.06 | 0 |
| rdkit | 2026.09.3 | 106.3 | 0 | 106.84 | 0.58 | 255.48 / 266.45 | 240.26 / 246.07 | 239.54 / 246.20 | 241.23 / 247.18 | 242.10 / 248.77 | 241.67 / 245.24 | 0 |

## 10,000,000 rows

| Arm | Version | Index build s | Index file MB | First answer s | Peak RSS GiB | 0.3 med/p95 ms | 0.5 med/p95 ms | 0.7 med/p95 ms | 0.9 med/p95 ms | 0.99 med/p95 ms | 1.0 med/p95 ms | Hit-ID diffs vs exact |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| chematic | 1.3.13 | 74.0 | 1096 | 5.36 | 2.67 | 186.35 / 225.08 | 152.06 / 181.63 | 13.65 / 18.17 | 3.99 / 7.34 | 0.42 / 0.78 | 0.24 / 0.63 | 0 |
| fpsim2 | 0.7.5 | 2060.5 | 1313 | 8.79 | 3.11 | 432.45 / 516.67 | 409.37 / 426.74 | 308.16 / 359.76 | 91.36 / 160.66 | 9.41 / 16.51 | 9.39 / 16.35 | 0 |
| rdkit | 2026.09.3 | 994.7 | 0 | 996.85 | 5.15 | 1853.60 / 1871.44 | 1845.14 / 1998.01 | 1847.61 / 1932.98 | 1824.14 / 1997.51 | 1819.71 / 1931.89 | 1804.38 / 1973.36 | 0 |

Times are one thread. Top-10 search at threshold 0.3 on 10,000,000 rows:

| Arm | Median | p95 | Queries differing from exact |
|---|---:|---:|---:|
| chematic | 149.77 | 196.47 | 0 |
| fpsim2 | 431.48 | 448.70 | 0 |
| rdkit | 1883.84 | 2021.78 | 0 |
