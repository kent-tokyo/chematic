# One-thread SMARTS batches

On Apple M4 / macOS 27.0.1 / CPython 3.13.6, 20 alternating fresh-process
pairs compare source revision `a083410f` to the one-thread branch in this PR.
Each process uses one fixed set of 100 mixed general and PAINS SMARTS and
processes 1,000 molecules in batches of 1, 10, 100 and 1,000. Each timed
operation covers all 1,000 molecules and all Python API calls for that size.
The first sample is the first 1,000 rows of the pinned ChEMBL 36 mirror, the
second the first 1,000 rows of `chembl_accuracy_corpus_4999.smi`.

| Input | Batch | SMILES input speedup | Parsed molecules speedup |
|---|---:|---:|---:|
| ChEMBL 36 mirror | 1 | 2.032 (2.020–2.044) | 2.000 (1.970–2.008) |
| ChEMBL 36 mirror | 10 | 1.087 (1.080–1.091) | 1.120 (1.107–1.127) |
| ChEMBL 36 mirror | 100 | 1.001 (0.994–1.009) | 1.000 (0.992–1.012) |
| ChEMBL 36 mirror | 1,000 | 0.999 (0.997–1.004) | 1.005 (1.002–1.010) |
| ChEMBL fixture | 1 | 1.992 (1.955–2.022) | 1.911 (1.888–1.928) |
| ChEMBL fixture | 10 | 1.079 (1.061–1.083) | 1.109 (1.101–1.120) |
| ChEMBL fixture | 100 | 1.003 (0.996–1.009) | 0.996 (0.991–1.008) |
| ChEMBL fixture | 1,000 | 0.999 (0.995–1.003) | 1.005 (1.001–1.010) |

Values are medians of paired baseline/candidate times and bootstrap 95%
intervals. Large batch results show little change; an interval containing 1
is not evidence of a speedup. These are fixed inputs on one shared host, not
a claim about all workloads. For batch size 1 the mirror's median total times
were 31.828 vs 15.637 ms for SMILES, and 25.211 vs 12.618 ms for parsed
molecules. On the fixture they were 34.523 vs 17.398 ms and 26.783 vs 14.101 ms.

`get_matches_smiles` includes parsing. `get_matches_many` operates on molecules
created before the timers; those molecules are reused across sizes, so later
sizes can use warmed perception caches. Pattern compilation, input reading,
normalization and SHA-256 are outside each timed interval. Batch sizes run in
ascending order within each worker. Both APIs use `n_threads=1`; the code
also keeps the existing `n_threads=0` meaning of one thread. The results from
every size, mode and pair have the same per-corpus output hash for both arms.
The [mirror observations](smarts-serial-paired.json) and
[fixture observations](smarts-serial-chembl-paired.json) contain all samples.
Median whole-process RSS was 50,462,720 vs 50,216,960 bytes for the mirror and
50,544,640 vs 50,249,728 bytes for the fixture; such high-water measurements
cannot prove memory never increases.

The actual workers are [mirror](smarts-serial-worker.py) and
[fixture](smarts-serial-worker-chembl.py); paths are local to the measurement.
A parameterized [runner](../../scripts/benchmarks/bench_smarts_single_thread.py)
implements the same measured calls and was smoke-tested over two pairs; it was
not the driver used for the reported 20 pairs. It takes corpus, pattern JSON,
baseline site and candidate site paths. The patterns are the mixed set from the
[SMARTS record at commit eae7040](https://github.com/kent-tokyo/chematic/blob/eae704010709c993bc55fe6909bb28327955b918/benchmarks/2026-12-08-million-smarts/README.md).
Its pattern JSON file SHA-256 was
`01e5e50284cb4e6e0bc79b7041b1f0c160d70a087cb3b8c95c21a6ef803d7e32`.
The full mirror SMILES file SHA-256 was
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`;
the fixture file SHA-256 was
`1c47371dcbe37f4e0a141bf545b72bf238de2761fa3894fa251a552d84728d3e`.
The input files are sliced to 1,000 rows for these measurements.

Baseline source wheel SHA-256 was
`5970183483a0fa3a409833307e5c446953954f34a8c8f08f6798aa486a8a7168`;
candidate source wheel SHA-256 was
`f87caf43765d1e7d4ecccb230b8427965ce37451b512eab78125a3748637db7b`.
The candidate wheel predates the test and formatting-only changes in the PR.
