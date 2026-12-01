# Paired Python performance measurements

These measurements compare the published PyPI 1.2.11 CPython 3.12 macOS
arm64 wheel (SHA-256 `5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`)
with a wheel built from commit `36941b508`. Candidate wheel and input hashes are
recorded in each `*-369.json` file. Both wheel packages were checked against
the files actually installed. The host was macOS arm64, CPython 3.12.13,
RDKit 2026.09.3, with `RAYON_NUM_THREADS=1`. Each arm ran in a fresh process;
arm order alternated across 20 pairs per corpus. The 95% interval is a
10,000-resample bootstrap interval for the median paired baseline/candidate ratio.

| Operation | Corpus, 3,000 rows | Baseline median | Candidate median | Paired ratio (95% interval) |
| --- | --- | ---: | ---: | ---: |
| SubstructLibrary construction | ChEMBL | 213.117 ms | 101.995 ms | 2.090 (2.085–2.098) |
| SubstructLibrary construction | NCI | 97.387 ms | 48.229 ms | 2.019 (2.010–2.026) |
| SMARTS query matching | RDKit.js | 1,372.946 ms | 622.295 ms | 2.206 (2.202–2.210) |
| SMARTS query matching | ChEMBL | 1,455.935 ms | 647.021 ms | 2.250 (2.243–2.255) |
| Replacement after preceding search-lane operations | ChEMBL | 692.694 ms | 405.549 ms | 1.704 (1.695–1.724) |
| Replacement after preceding search-lane operations | NCI | 247.825 ms | 107.656 ms | 2.301 (2.291–2.309) |
| Replacement on freshly parsed molecules | ChEMBL | 703.592 ms | 447.560 ms | 1.570 (1.568–1.575) |
| Replacement on freshly parsed molecules | NCI | 255.225 ms | 134.225 ms | 1.905 (1.898–1.909) |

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
the earlier candidate `c0d2e84e1`; `-f23`, `-0e5`, and `-369` identify later candidates.
Reproduce using `scripts/benchmarks/bench_three_operations_paired.py --help`,
with RDKit installed and the baseline and candidate wheels extracted into
separate site directories. The `replace_cold` mode measures the fresh-molecule
condition. The hash of the paired harness at `f23a59e00` was
`9f06b695db7317eaa293d283e732209e931f0989a70547d4576f2731d3e3b9d8`,
also used for `replace-0e5.json`. The other `-0e5` and all `-369` files record the newer
harness hash used for their measurements.
