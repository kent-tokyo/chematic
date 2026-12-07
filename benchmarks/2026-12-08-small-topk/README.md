# Prepared fingerprint search for small top-k

On one Apple M4 host, compare the source at commit `e24b6545` (including the
exact-threshold optimization) with this branch's bounded-heap implementation.
Both CPython 3.13 source-built wheels index one million ChEMBL-derived SMILES
as RDKit-compatible 2048-bit ECFP4 fingerprints. Six fresh-process blocks
alternated baseline/candidate order and searched ten fixed input molecules.
The timer includes query parsing and fingerprinting and returning Python
results, but excludes file reading and index construction.

The following times are medians across all 60 query observations for each
setting; speedups are the medians of per-block, per-query baseline/candidate
ratios. Ordered results and scores produced identical hashes in every pair.

| Operation | k | Baseline ms | Candidate ms | Paired speedup |
|---|---:|---:|---:|---:|
| `search` | 1 | 6.398 | 5.994 | 1.067× |
| `search` | 10 | 12.792 | 5.991 | 2.137× |
| `search` | 16 | 12.775 | 6.014 | 2.126× |
| `search` | 17 | 12.778 | 12.798 | 0.999× |
| `search_threshold`, threshold 0 | 1 | 7.873 | 5.979 | 1.317× |
| `search_threshold`, threshold 0 | 10 | 14.219 | 5.971 | 2.376× |
| `search_threshold`, threshold 0 | 16 | 14.230 | 5.981 | 2.377× |
| `search_threshold`, threshold 0 | 17 | 14.252 | 14.098 | 1.008× |

A separate six-pair experiment with 100 queries per pair tested the database
size boundary, again using `search`. Medians below combine the 600 timing
observations for each setting and compute ratios for matching block/query.
The raw measurements for k=1, 10, 16 and 17 are retained.

| Indexed molecules | k | Baseline µs | Candidate µs | Paired speedup |
|---:|---:|---:|---:|---:|
| 4,095 | 10 | 59.98 | 60.06 | 1.000× |
| 4,096 | 10 | 59.29 | 34.56 | 1.717× |
| 10,000 | 10 | 134.87 | 69.42 | 1.944× |

The optimized path is used for k <= 16 on indexes of at least 4,096 entries,
for unrestricted search and threshold 0 only. Other thresholds and larger k
retain the existing ranking path. Observed process peak RSS in the million-row
runs also includes the input list, index construction, allocator state and all
other tested queries; it is not a clean measurement of heap memory savings.
One dataset, ten million-row queries and one host do not establish general
performance. Index build and end-to-end file costs are not included.

Input SHA-256:
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`
([provenance and extraction](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md)).
Baseline wheel SHA-256:
`9f02e59655b4d79154785f6df895279cd917b07038754c38996cc9defe15a10e`;
candidate wheel SHA-256:
`4139e9968726e1f5ffdc7167324b684a797182e502759350ccfbae626f996603`.
The [million results](million-results.json), [million worker](million-worker.py),
[million driver](million-driver.py), [small results](small-results.json),
[small worker](small-worker.py), and [small driver](small-driver.py) preserve
the actual run; paths must be adjusted on other hosts.
