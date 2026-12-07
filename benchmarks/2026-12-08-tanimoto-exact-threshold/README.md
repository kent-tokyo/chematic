# Exact-threshold Tanimoto search on one million molecules

This compares a source build of `a083410f` to this branch's exact-threshold
optimization using CPython 3.13 on one Apple M4 host, macOS 27.0.1. The index
contains one million ChEMBL-derived SMILES and RDKit-compatible ECFP4 2048-bit
fingerprints. For six fresh-process blocks, build order alternated between
baseline and candidate. Each process searched the same ten corpus queries at
five thresholds and two limits (except the million-result limit at threshold
zero). Timed calls include Python and query fingerprint construction; input
reading and index construction are excluded. These are warm in-memory searches,
not full pipeline timings.

The following are medians across all 60 query observations per setting; the
speedup is the median of the 60 same-block, same-query baseline/candidate
ratios, so it need not equal the ratio of the two displayed medians.

| Threshold | Limit | Baseline ms | Candidate ms | Paired speedup |
|---:|---:|---:|---:|---:|
| 0.0 | 10 | 14.241 | 14.261 | 1.001× |
| 0.5 | 10 | 5.911 | 5.915 | 0.999× |
| 0.5 | 1,000,000 | 5.908 | 5.912 | 0.999× |
| 0.7 | 10 | 5.918 | 5.914 | 1.000× |
| 0.7 | 1,000,000 | 5.913 | 5.915 | 1.000× |
| 0.9 | 10 | 5.911 | 5.911 | 1.000× |
| 0.9 | 1,000,000 | 5.928 | 5.911 | 1.002× |
| 1.0 | 10 | 5.907 | 1.825 | 3.251× |
| 1.0 | 1,000,000 | 5.918 | 1.805 | 3.288× |

All paired result hashes agree for all settings and blocks. The result hash
covers the ordered JSON output for the ten queries, including indices and
scores; the worker also checks that the full index was built without failures.
The fixed sample is not a proof of performance on other populations or hosts.
The candidate wheel was built from the same code as this change before a
format-only edit. Source build wheel SHA-256 values are
`5970183483a0fa3a409833307e5c446953954f34a8c8f08f6798aa486a8a7168`
(baseline) and
`9f02e59655b4d79154785f6df895279cd917b07038754c38996cc9defe15a10e`
(candidate).

The input has SHA-256
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`;
see the [input extraction and provenance](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md).
The [worker](worker.py), [driver](run-pairs.py), and [raw results](results.json)
are preserved as run; their local paths must be adjusted on other machines.
