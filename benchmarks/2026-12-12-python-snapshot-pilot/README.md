# Python prepared-index snapshot pilot (2026-12-12)

This is a small Apple M4 pilot of the source candidate in #1997, built as a
local **debug** CPython 3.13.6 wheel. It is not a published release, FPSim2
comparison, cold-cache test, memory-mapped index or million-record result.
The candidate wheel SHA-256 was
`fa038cc75995ed4112ed8ea272665b7687d74bf3349ffbfd63ae92e8c30`.

Three sequential build/save processes and three separate reload processes
alternated on macOS 27.2.1 arm64. The processes used
`RAYON_NUM_THREADS=1` and `OMP_NUM_THREADS=1`; CPU affinity and filesystem
cache were not controlled. Input was all 10,000 rows of
`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`, SHA-256
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
Twenty evenly spaced input rows were queried at Tanimoto >= 0.9 using the
2048-bit radius-2 RDKit-compatible profile. The timed build includes parsing,
fingerprinting and population sorting. Save includes checksums and file sync;
load includes checksums, mapping validation and re-sorting. Queries are not
included in these times. Peak RSS is for the entire process, not index memory.

| Median of three processes | Value |
| --- | ---: |
| Build | 1465.389 ms |
| Save | 122.071 ms |
| Load | 95.597 ms |
| Peak RSS, build process | 67,223,552 bytes |
| Peak RSS, load process | 61,931,520 bytes |
| Snapshot size | 3,059,140 bytes |

The six compressed JSON records preserve individual times, input and snapshot
hashes, rejected positions, and complete result lists. All six indexed all
10,000 inputs with no refusals, produced the same snapshot SHA-256 and returned
identical ordered IDs and scores for all 20 queries. This establishes agreement
on this fixed dataset; it is not an independent correctness oracle. The short,
unpinned runs with uncontrolled caching should not be generalized to production scale.

Reproduce using `scripts/benchmarks/bench_python_index_snapshot.py` with a
locally installed candidate wheel, running `--phase build` and `--phase load`
in separate processes and recording the wheel hash and host externally.

Check comparability and recompute the medians from the retained records:

```sh
python3 scripts/benchmarks/verify_python_index_snapshot.py \
  benchmarks/2026-12-12-python-snapshot-pilot/{build,load}-{1,2,3}.json.gz
```

The verifier rejects differing input, query results, snapshot identity and run
settings; it does not establish independent chemical correctness or cold-cache
performance.

New runs also record `query_samples_ms`, in query order, with `null` for a
refused query, and `query_ms` median and nearest-rank p95 over accepted queries.
Each sample includes the complete threshold-search call and collection of all
returned hits. The existing pilot files predate these fields. A small number of
queries does not support a stable tail-latency estimate.
