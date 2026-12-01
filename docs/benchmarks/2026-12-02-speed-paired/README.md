# Paired Python performance measurements

These measurements compare the published PyPI 1.2.11 CPython 3.12 macOS
arm64 wheel (SHA-256 `5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`)
with wheels built from commit `36a67563d` (index, SMARTS and replacement
after preceding operations) and `de68f8803` (replacement on freshly parsed
molecules). Candidate wheel and input hashes are recorded in the corresponding
JSON files. Both wheel packages were checked against
the files actually installed. The host was macOS arm64, CPython 3.12.13,
RDKit 2026.09.3, with `RAYON_NUM_THREADS=1`. Each arm ran in a fresh process;
arm order alternated across 20 pairs per corpus. The 95% interval is a
10,000-resample bootstrap interval for the median paired baseline/candidate ratio.

| Operation | Corpus, 3,000 rows | Baseline median | Candidate median | Paired ratio (95% interval) |
| --- | --- | ---: | ---: | ---: |
| SubstructLibrary construction | ChEMBL | 211.503 ms | 101.542 ms | 2.088 (2.080–2.090) |
| SubstructLibrary construction | NCI | 97.333 ms | 48.271 ms | 2.016 (2.013–2.023) |
| SMARTS query matching | RDKit.js | 1,371.480 ms | 621.203 ms | 2.203 (2.199–2.210) |
| SMARTS query matching | ChEMBL | 1,457.922 ms | 646.197 ms | 2.258 (2.253–2.265) |
| Replacement after preceding search-lane operations | ChEMBL | 690.096 ms | 338.508 ms | 2.037 (2.031–2.045) |
| Replacement after preceding search-lane operations | NCI | 246.405 ms | 89.232 ms | 2.761 (2.754–2.773) |
| Replacement on freshly parsed molecules | ChEMBL | 709.800 ms | 371.436 ms | 1.903 (1.896–1.908) |
| Replacement on freshly parsed molecules | NCI | 256.412 ms | 113.063 ms | 2.271 (2.260–2.280) |

Replacement includes conversion of every product to canonical SMILES. In the
search-lane workload, earlier operations include deletion, which may warm the
candidate's source-molecule cache. The fresh-molecule workload has no preceding
operations but still executes six queries sequentially, so later queries may
reuse per-molecule caches. The 2x replacement target remains unmet on ChEMBL with freshly parsed
molecules.

Index construction excludes parsing; the JSON also records first and combined
30-query search times. SMARTS matches 946 RDKit patterns against each molecule,
excluding pattern compilation and input parsing. Each block compares parse
outcomes and all captured result digests between arms; all matched. These fixed
samples do not establish speedups for every input or platform.

The JSON files retain individual blocks, input and wheel hashes, parse outcomes,
result digests and confidence intervals. Files without a commit suffix record
the earlier candidate `c0d2e84e1`; `-f23`, `-0e5`, `-369`, `-5dac`, `-112`, `-36a`, and `-de68` identify
later candidates.
Reproduce using `scripts/benchmarks/bench_three_operations_paired.py --help`,
with RDKit installed and the baseline and candidate wheels extracted into
separate site directories. The `replace_cold` mode measures the fresh-molecule
condition. The hash of the paired harness at `f23a59e00` was
`9f06b695db7317eaa293d283e732209e931f0989a70547d4576f2731d3e3b9d8`,
also used for `replace-0e5.json`. The other `-0e5` and all `-369` and `-5dac`
files record the newer harness hash used for their measurements.
