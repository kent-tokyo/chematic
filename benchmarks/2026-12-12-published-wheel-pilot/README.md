# Published wheel comparison pilot (2026-12-12)

This pilot compares the published CPython 3.13 macOS arm64 wheels of chematic
1.3.4 and 1.3.5 using `scripts/benchmarks/compare_published_wheels.py`. It is
not the requested million-row or Linux x86-64 comparison, and does not compare
RDKit, COSMolKit, FPSim2 or persisted indexes.

- Host: macOS 27.2.1 arm64, CPython 3.13.6; `RAYON_NUM_THREADS=1` and
  `OMP_NUM_THREADS=1`. Runs were separate processes on one host, not pinned to
  a core. The script checks the installed extension against the supplied wheel.
- Input: repository `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`,
  SHA-256 `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
  All 10,000 rows; eight fixed SMARTS; 20 evenly spaced input queries.
- Wheel SHA-256: 1.3.4 `4f8f7dcee7a1394faf69d621b6fc2d503db0cf04549efbb5837365f3555704b4`;
  1.3.5 `9d10644cfd444408c8976c2c7c47cb6807d0f970e33ffdbf8b040e01bf65a35a`.
- Six sequential processes in order 1.3.4, 1.3.5, 1.3.5, 1.3.4, 1.3.4,
  1.3.5. Every process constructs an in-memory 2048-bit RDKit-compatible
  radius-2 index. Search is inclusive Tanimoto >= 0.9 with `k=len(index)`;
  20 queries are repeated three times without a separate warm-up. Times include
  query fingerprinting and Python result conversion. SMARTS time covers
  parsing plus a `SmartsSet` match per molecule, excluding query compilation.
- The compressed JSON files contain exact decisions, search IDs and scores,
  refused indices, input configuration and whole-process peak RSS. They contain
  60 latency samples summarized per process; p95 is the nearest-rank p95 across
  those mixed-query samples. They do not contain per-query raw timings.

| Metric | 1.3.4 | 1.3.5 |
| --- | ---: | ---: |
| Index construction, median of 3 processes (ms) | 154.510 | 138.984 |
| Query latency, median of 3 process medians (ms) | 0.0277 | 0.0287 |
| Query latency, median of 3 process p95s (ms) | 0.0394 | 0.0388 |
| Parse + 8 SMARTS, median of 3 processes (ms) | 225.555 | 141.666 |
| Whole-process peak RSS, median of 3 (bytes) | 135692288 | 140099584 |

All six processes returned identical 20 search result lists (IDs, order, and
scores), identical per-molecule SMARTS match lists, and zero index or parse
refusals. This is output agreement on this dataset, not an independent chemical
correctness oracle. Process order and short timings leave the measurements
susceptible to host noise; they are not a general speed ranking.

To verify two uncompressed output records, run:

```sh
python3 scripts/benchmarks/check_published_wheel_agreement.py version-a.json version-b.json
```

The checker rejects different input conditions or missing decision/results
arrays (exit 2), reports differing row/query positions (exit 1), and uses exit
0 only for exact equality of the recorded decisions and results. It does not
prove that equal host metadata means the processes ran on the same machine.

Later runs also retain individual search latency samples and identify query
positions rejected during parsing; rejected queries have `null` results and do
not contribute latency samples. If every query is rejected, the timing summary
contains null median and p95. The six pilot records above predate these fields.
