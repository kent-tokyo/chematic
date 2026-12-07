# Ten-million-entry similarity search with repeated data

This is a **synthetic scaling test**, not a corpus of ten million distinct
molecules. It repeats the first one million rows of a third-party ChEMBL 36
mirror ten times in the same order and builds a ten-million-entry index.
The original million rows were not deduplicated, and every row is then
repeated ten times. Repetition changes hit counts, locality and fingerprint
populations; these timings cannot stand in for a ten-million-distinct-molecule
or end-to-end virtual-screening result. The raw JSON field named
`unique_source_rows` is a count of source rows, not a distinct-molecule count.

On one Apple M4/macOS 27.0.1 host with CPython 3.13, source-built wheels for
commit `a083410f` and the candidate containing PRs #1737, #1741 and #1742
built a `rdkit_ecfp4` prepared index for all ten million entries. Three
fresh-process pairs alternated order. Each searched five fixed source rows
with k=10. A timed search includes query parsing, fingerprinting and Python
result conversion, but excludes reading input and building the index.

| Search | Baseline median ms | Candidate median ms | Median paired speedup |
|---|---:|---:|---:|
| Top 10, no threshold | 124.46 | 59.78 | 2.070× |
| Threshold 0.7 | 58.96 | 58.84 | 1.001× |
| Threshold 0.9 | 58.95 | 58.87 | 1.000× |
| Threshold 0.99 | 58.98 | 13.65 | 4.327× |
| Threshold 1.0 | 58.97 | 18.95 | 3.117× |

Each time is the median of the 15 query observations across three blocks;
ratios are the median of per-block, same-query baseline/candidate ratios. All
ordered-result hashes agree in all pairs. Index build medians were 88.578 s
and 88.569 s. Median process peak RSS was 3.512 GiB and 3.620 GiB. Peak RSS
includes input strings, index construction, all timed searches and allocator
state; it does not isolate the additional bucket storage. These observations
cover only this repeated dataset, five queries and one host. They compare
combined pending source changes with their original baseline, not a released
package or an external competitor. At threshold 0.99 the 10-result outputs
for this repeated sample are the same as threshold 1.0 outputs.

The original million-row input SHA-256 is
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`;
[its provenance and mirror limitations](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md)
are documented separately. Baseline wheel SHA-256:
`5970183483a0fa3a409833307e5c446953954f34a8c8f08f6798aa486a8a7168`.
Candidate wheel SHA-256:
`0e2e3aead554e257e201fe3b5c0d1a6d6cbc98595b45385cf236dd65fb747561`.
The [raw observations](results.json), [worker](worker.py), and [driver](driver.py)
are retained as run; local paths must be changed on another host. They require
substantial memory and take several minutes. The ten-million-entry array is
constructed in memory and no expanded input file is required.
