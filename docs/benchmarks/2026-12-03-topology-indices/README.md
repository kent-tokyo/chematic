# Topology descriptor measurements

Baseline `bedc7b4a44eddaf3f908cc8686d5c5be5a10c087` and candidate `d8cec90cd` were built as CPython 3.12 release wheels on macOS 27.0.1 arm64 with Rust 1.100.0. Baseline wheel SHA-256 `803d4aee9a6ea76090e0c0f671f04adcfb83520539705622e6450cea5daa48f4`, candidate wheel SHA-256 `c52cce0822421ad32807ab6c5d2f5a6c37a546aa000a8d3fe87368483763043e`.

The ChEMBL and NCI cases use the first 31 parseable molecules with at least 50 heavy atoms. The chain case has eight carbon atoms. Each timed batch calls the descriptor once on each of 248 freshly parsed molecules, with parsing outside the timed interval. Each process reports the median of seven batches. Twenty fresh-process pairs alternate baseline and candidate order. The interval is the percentile bootstrap of the paired median ratio, with 10,000 resamples. The benchmark rejects any difference in the 31 returned values. Python dispatch is included.

| Case | Operation | Baseline µs | Candidate µs | Median speedup | 95% lower bound |
| --- | --- | ---: | ---: | ---: | ---: |
| ChEMBL | AutoCorr2D | 98.50 | 11.46 | 8.58× | 8.54× |
| ChEMBL | Padmakar–Ivan | 58.15 | 6.21 | 9.33× | 9.14× |
| ChEMBL | Wiener | 50.43 | 7.83 | 6.44× | 6.25× |
| NCI | AutoCorr2D | 48.50 | 6.86 | 7.07× | 7.03× |
| NCI | Padmakar–Ivan | 25.05 | 1.27 | 19.76× | 19.58× |
| NCI | Wiener | 21.43 | 3.63 | 5.90× | 5.88× |
| C8 chain | AutoCorr2D | 1.80 | 0.70 | 2.56× | 2.53× |
| C8 chain | Padmakar–Ivan | 0.99 | 0.31 | 3.22× | 3.13× |
| C8 chain | Wiener | 0.73 | 0.29 | 2.49× | 2.43× |

The source fixtures have SHA-256 `1c47371dcbe37f4e0a141bf545b72bf238de2761fa3894fa251a552d84728d3e` for ChEMBL and `1d9fa413f33c4d2e2f2da9742cdbd7ce8f39d33b0b7fd78ce012a0b7f24e031d` for NCI. Reproduce using `scripts/benchmarks/bench_topology_indices_paired.py` with `--baseline` and `--candidate` pointing to extracted wheels. Individual timings and output digests are in `paired.json`.

On a 999-atom ring, the median of five process high-water RSS increases was 12,599,296 versus 180,224 bytes for AutoCorr2D, 8,388,608 versus 114,688 bytes for Padmakar–Ivan, and 180,224 versus 98,304 bytes for Wiener. These are process-level high-water changes measured after parsing and can vary with allocator behavior. Raw observations are in `memory.json` and the worker is `scripts/benchmarks/bench_topology_memory.py`. This observation does not bound memory on every graph.
