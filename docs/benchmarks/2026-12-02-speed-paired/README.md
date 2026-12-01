# Paired Python performance measurements

These measurements compare the published PyPI 1.2.11 CPython 3.12 macOS
arm64 wheel (SHA-256 `5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`)
with a wheel built from commit `0e5edc511`. Candidate wheel and input hashes are
recorded in each `*-0e5.json` file. Both wheel packages were checked against
the files actually installed. The host was macOS arm64, CPython 3.12.13,
RDKit 2026.09.3, with `RAYON_NUM_THREADS=1`. Each arm ran in a fresh process;
arm order alternated across 20 pairs per corpus. The 95% interval is a
10,000-resample bootstrap interval for the median paired baseline/candidate ratio.

| Operation | Corpus, 3,000 rows | Baseline median | Candidate median | Paired ratio (95% interval) |
| --- | --- | ---: | ---: | ---: |
| SubstructLibrary construction | ChEMBL | 215.464 ms | 103.156 ms | 2.092 (2.084–2.109) |
| SubstructLibrary construction | NCI | 97.291 ms | 48.182 ms | 2.020 (2.015–2.025) |
| SMARTS query matching | RDKit.js | 1,371.835 ms | 622.840 ms | 2.204 (2.198–2.209) |
| SMARTS query matching | ChEMBL | 1,475.261 ms | 657.977 ms | 2.245 (2.240–2.261) |
| Replacement after preceding search-lane operations | ChEMBL | 688.750 ms | 448.272 ms | 1.537 (1.532–1.541) |
| Replacement after preceding search-lane operations | NCI | 246.697 ms | 107.745 ms | 2.294 (2.280–2.307) |
| Replacement on freshly parsed molecules | ChEMBL | 715.680 ms | 505.891 ms | 1.409 (1.388–1.417) |
| Replacement on freshly parsed molecules | NCI | 261.506 ms | 138.159 ms | 1.901 (1.887–1.912) |

Replacement includes conversion of every product to canonical SMILES. In the
search-lane workload, earlier operations include deletion, which may warm the
candidate's source-molecule cache. The fresh-molecule workload has no preceding
operations but still executes six queries sequentially, so later queries may
reuse per-molecule caches. The NCI result after preceding operations does not
establish a 2x improvement for fresh molecules. The 2x replacement target remains
unmet on ChEMBL in both conditions and on NCI in the fresh-molecule condition.

Index construction excludes parsing; the JSON also records first and combined
30-query search times. SMARTS matches 946 RDKit patterns against each molecule,
excluding pattern compilation and input parsing. Each block compares parse
outcomes and all captured result digests between arms; all matched. These fixed
samples do not establish speedups for every input or platform.

The JSON files retain individual blocks, input and wheel hashes, parse outcomes,
result digests and confidence intervals. Files without a commit suffix record
the earlier candidate `c0d2e84e1`; `-f23` and `-0e5` identify later candidates.
Reproduce using `scripts/benchmarks/bench_three_operations_paired.py --help`,
with RDKit installed and the baseline and candidate wheels extracted into
separate site directories. The `replace_cold` mode measures the fresh-molecule
condition. The hash of the paired harness at `f23a59e00` was
`9f06b695db7317eaa293d283e732209e931f0989a70547d4576f2731d3e3b9d8`,
also used for `replace-0e5.json`. The other `-0e5` files record the newer
harness hash used for their measurements.
