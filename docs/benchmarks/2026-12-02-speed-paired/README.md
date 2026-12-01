# Paired Python performance measurements

These measurements compare the published PyPI 1.2.11 CPython 3.12 macOS
arm64 wheel (SHA-256 `5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`)
with a wheel built from commit `f23a59e00`. The candidate wheel hash and
input hashes are recorded in each `*-f23.json` file. Both wheel packages were
checked against the files actually installed for the measurement. The host was
macOS arm64, CPython 3.12.13, RDKit 2026.09.3, with `RAYON_NUM_THREADS=1`.
Each arm ran in a fresh process; arm order alternated across 20 pairs per
corpus. The 95% interval is a 10,000-resample bootstrap interval for the median
of the paired baseline/candidate ratios.

| Operation | Corpus, 3,000 rows | Baseline median | Candidate median | Paired ratio (95% interval) |
| --- | --- | ---: | ---: | ---: |
| SubstructLibrary construction | ChEMBL | 211.537 ms | 101.334 ms | 2.087 (2.082–2.091) |
| SubstructLibrary construction | NCI | 97.228 ms | 48.282 ms | 2.012 (2.007–2.017) |
| SMARTS query matching | RDKit.js | 1,371.320 ms | 618.442 ms | 2.217 (2.211–2.223) |
| SMARTS query matching | ChEMBL | 1,456.453 ms | 643.572 ms | 2.261 (2.257–2.266) |
| Substructure replacement | ChEMBL | 690.017 ms | 483.088 ms | 1.427 (1.421–1.433) |
| Substructure replacement | NCI | 249.729 ms | 127.201 ms | 1.944 (1.934–1.960) |

The replacement timings include converting every resulting product to
canonical SMILES, and use the existing search-lane benchmark's preceding
operations. They do not meet the 2x target. Index construction excludes parsing;
the JSON also records the first and combined 30-query search times. SMARTS
matches 946 RDKit patterns against each molecule, excluding pattern compilation
and input parsing from the reported time. Each block compares parse outcomes and
all captured result digests between the arms; all matched. These are measurements
on fixed samples, not a claim about every input or platform.

The JSON files retain individual blocks, input and wheel hashes, parse outcomes,
result digests and confidence intervals. Files without the `-f23` suffix record
the earlier candidate `c0d2e84e1`. Reproduce using
`scripts/benchmarks/bench_three_operations_paired.py --help`, with RDKit installed
and the baseline and candidate wheels extracted into separate site directories.
The supporting benchmark scripts and workload definitions are at the measured
commit. The hash of the paired harness was
`9f06b695db7317eaa293d283e732209e931f0989a70547d4576f2731d3e3b9d8`.
