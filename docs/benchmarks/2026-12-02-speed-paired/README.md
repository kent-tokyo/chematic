# Paired Python performance measurements

These measurements compare the published PyPI 1.2.11 CPython 3.12 macOS
arm64 wheel (SHA-256 `5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`)
with a wheel built from commit `5dac95d9c`. Candidate wheel and input hashes are
recorded in each `*-5dac.json` file. Both wheel packages were checked against
the files actually installed. The host was macOS arm64, CPython 3.12.13,
RDKit 2026.09.3, with `RAYON_NUM_THREADS=1`. Each arm ran in a fresh process;
arm order alternated across 20 pairs per corpus. The 95% interval is a
10,000-resample bootstrap interval for the median paired baseline/candidate ratio.

| Operation | Corpus, 3,000 rows | Baseline median | Candidate median | Paired ratio (95% interval) |
| --- | --- | ---: | ---: | ---: |
| SubstructLibrary construction | ChEMBL | 211.430 ms | 99.884 ms | 2.117 (2.114–2.123) |
| SubstructLibrary construction | NCI | 97.278 ms | 47.787 ms | 2.033 (2.031–2.040) |
| SMARTS query matching | RDKit.js | 1,372.660 ms | 628.077 ms | 2.186 (2.178–2.192) |
| SMARTS query matching | ChEMBL | 1,465.320 ms | 653.776 ms | 2.235 (2.222–2.246) |
| Replacement after preceding search-lane operations | ChEMBL | 689.243 ms | 355.864 ms | 1.937 (1.929–1.946) |
| Replacement after preceding search-lane operations | NCI | 246.630 ms | 95.564 ms | 2.585 (2.572–2.595) |
| Replacement on freshly parsed molecules | ChEMBL | 700.634 ms | 398.680 ms | 1.758 (1.757–1.762) |
| Replacement on freshly parsed molecules | NCI | 255.260 ms | 122.021 ms | 2.092 (2.083–2.099) |

Replacement includes conversion of every product to canonical SMILES. In the
search-lane workload, earlier operations include deletion, which may warm the
candidate's source-molecule cache. The fresh-molecule workload has no preceding
operations but still executes six queries sequentially, so later queries may
reuse per-molecule caches. The 2x replacement target remains unmet on ChEMBL in
both conditions.

Index construction excludes parsing; the JSON also records first and combined
30-query search times. SMARTS matches 946 RDKit patterns against each molecule,
excluding pattern compilation and input parsing. Each block compares parse
outcomes and all captured result digests between arms; all matched. These fixed
samples do not establish speedups for every input or platform.

The JSON files retain individual blocks, input and wheel hashes, parse outcomes,
result digests and confidence intervals. Files without a commit suffix record
the earlier candidate `c0d2e84e1`; `-f23`, `-0e5`, `-369`, and `-5dac` identify
later candidates.
Reproduce using `scripts/benchmarks/bench_three_operations_paired.py --help`,
with RDKit installed and the baseline and candidate wheels extracted into
separate site directories. The `replace_cold` mode measures the fresh-molecule
condition. The hash of the paired harness at `f23a59e00` was
`9f06b695db7317eaa293d283e732209e931f0989a70547d4576f2731d3e3b9d8`,
also used for `replace-0e5.json`. The other `-0e5` and all `-369` and `-5dac`
files record the newer harness hash used for their measurements.
