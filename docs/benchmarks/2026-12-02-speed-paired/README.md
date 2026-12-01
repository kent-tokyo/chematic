# Paired Python performance measurements

These measurements compare the published PyPI 1.2.11 CPython 3.12 macOS
arm64 wheel (SHA-256 `5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`)
with a wheel built from commit `6bde462ca`. Candidate wheel and input hashes
are recorded in the corresponding `*-6bde.json` files. Both wheel packages were
checked against the files actually installed. The host was macOS arm64, CPython 3.12.13,
RDKit 2026.09.3, with `RAYON_NUM_THREADS=1`. Each arm ran in a fresh process;
arm order alternated across 20 pairs per corpus. The 95% interval is a
10,000-resample bootstrap interval for the median paired baseline/candidate ratio.

| Operation | Corpus, 3,000 rows | Baseline median | Candidate median | Paired ratio (95% interval) |
| --- | --- | ---: | ---: | ---: |
| SubstructLibrary construction | ChEMBL | 211.897 ms | 100.506 ms | 2.111 (2.104–2.116) |
| SubstructLibrary construction | NCI | 97.425 ms | 47.926 ms | 2.032 (2.026–2.037) |
| SMARTS query matching | RDKit.js | 1,372.686 ms | 619.151 ms | 2.219 (2.214–2.223) |
| SMARTS query matching | ChEMBL | 1,454.874 ms | 643.881 ms | 2.260 (2.252–2.265) |
| Replacement after preceding search-lane operations | ChEMBL | 689.149 ms | 293.597 ms | 2.351 (2.340–2.353) |
| Replacement after preceding search-lane operations | NCI | 246.860 ms | 80.823 ms | 3.058 (3.046–3.070) |
| Replacement on freshly parsed molecules | ChEMBL | 701.808 ms | 332.675 ms | 2.108 (2.084–2.113) |
| Replacement on freshly parsed molecules | NCI | 255.804 ms | 103.854 ms | 2.465 (2.457–2.469) |

Replacement includes conversion of every product to canonical SMILES. In the
search-lane workload, earlier operations include deletion, which may warm the
candidate's source-molecule cache. The fresh-molecule workload has no preceding
operations but still executes six queries sequentially, so later queries may
reuse per-molecule caches. Both replacement conditions exceeded 2x on these two
samples, including the lower endpoint of the 95% interval.

Index construction excludes parsing; the JSON also records first and combined
30-query search times. SMARTS matches 946 RDKit patterns against each molecule,
excluding pattern compilation and input parsing. Each block compares parse
outcomes and all captured result digests between arms; all matched. These fixed
samples do not establish speedups for every input or platform.

The JSON files retain individual blocks, input and wheel hashes, parse outcomes,
result digests and confidence intervals. Files without a commit suffix record
the earlier candidate `c0d2e84e1`; `-f23`, `-0e5`, `-369`, `-5dac`, `-112`, `-36a`, `-de68`, and `-6bde` identify
later candidates.
Reproduce using `scripts/benchmarks/bench_three_operations_paired.py --help`,
with RDKit installed and the baseline and candidate wheels extracted into
separate site directories. The `replace_cold` mode measures the fresh-molecule
condition. The hash of the paired harness at `f23a59e00` was
`9f06b695db7317eaa293d283e732209e931f0989a70547d4576f2731d3e3b9d8`,
also used for `replace-0e5.json`. The other `-0e5` and all `-369` and `-5dac`
files record the newer harness hash used for their measurements.
