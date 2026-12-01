# Paired Python performance measurements

These measurements compare the published PyPI 1.2.11 CPython 3.12 macOS
arm64 wheel (SHA-256 `5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`)
with a wheel built from commit `c0d2e84e1` (SHA-256
`706c7ffa17260821e2f8a0e03b1145ff73e97cc570ae064c90a863dc97ffe18b`).
Both wheel packages were checked against the files actually installed for the
measurement. The host was macOS arm64, CPython 3.12.13, RDKit 2026.09.3,
with `RAYON_NUM_THREADS=1`. Each arm ran in a fresh process; arm order
alternated across 20 pairs per corpus. The 95% interval is a 10,000-resample
bootstrap interval for the median of the paired baseline/candidate ratios.

| Operation | Corpus, 3,000 rows | Baseline median | Candidate median | Paired ratio (95% interval) |
| --- | --- | ---: | ---: | ---: |
| SubstructLibrary construction | ChEMBL | 211.951 ms | 101.518 ms | 2.087 (2.082–2.094) |
| SubstructLibrary construction | NCI | 97.364 ms | 48.414 ms | 2.012 (2.002–2.021) |
| SMARTS query matching | RDKit.js | 1,373.282 ms | 619.162 ms | 2.220 (2.210–2.224) |
| SMARTS query matching | ChEMBL | 1,459.291 ms | 644.149 ms | 2.265 (2.260–2.270) |
| Substructure replacement | ChEMBL | 690.380 ms | 534.830 ms | 1.292 (1.288–1.297) |
| Substructure replacement | NCI | 246.639 ms | 143.618 ms | 1.716 (1.711–1.723) |

The replacement timings include converting every resulting product to
canonical SMILES, and use the existing search-lane benchmark's preceding
operations. They do not meet the 2x target. Index construction excludes parsing;
the JSON also records the first and combined 30-query search times. SMARTS
matches 946 RDKit patterns against each molecule, excluding pattern compilation
and input parsing from the reported time. Each block compares parse outcomes and
all captured result digests between the arms; all matched. These are measurements
on fixed samples, not a claim about every input or platform.

The later candidate at commit `f23a59e00` was also measured against the same
published wheel with 20 alternating pairs per corpus, using the same harness.
Replacement measured 690.017 ms versus 483.088 ms on ChEMBL (paired ratio
1.427, 95% interval 1.421–1.433), and 249.729 ms versus 127.201 ms on NCI
(paired ratio 1.944, 95% interval 1.934–1.960). Parse and output digests
matched for every pair. Both remain below the 2x target. The candidate wheel
SHA-256 is recorded with the raw blocks in `replace-f23.json`.

The JSON files retain individual blocks, input and wheel hashes, parse
outcomes, result digests and confidence intervals. Reproduce using
`scripts/benchmarks/bench_three_operations_paired.py --help`, with RDKit installed
and the baseline and candidate wheels extracted into separate site directories.
The supporting benchmark scripts and workload definitions are at the measured
commit. The hash of the paired harness was
`9f06b695db7317eaa293d283e732209e931f0989a70547d4576f2731d3e3b9d8`.
