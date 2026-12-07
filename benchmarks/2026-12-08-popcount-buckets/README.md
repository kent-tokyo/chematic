# Selective Tanimoto searches with population buckets

On one Apple M4 host, compare source-built CPython 3.13 wheels for commit
`65f82132` and this branch's population-bucket index. Both index one million
ChEMBL-derived SMILES as RDKit-compatible ECFP4 fingerprints. Six
fresh-process blocks alternated baseline/candidate order and searched ten fixed
input molecules. The timer includes query parsing, fingerprint construction
and returning Python results; file reading and index construction are outside
it. The wheel was built before a format-only simplification of the condition.

Times below are medians across 60 query observations for each setting;
speedups are medians of the 60 per-block, same-query baseline/candidate
ratios. Every paired result hash agreed, including order and score.

| Threshold | k | Baseline ms | Candidate ms | Paired speedup |
|---:|---:|---:|---:|---:|
| 0.0 | 10 | 5.983 | 5.992 | 0.997× |
| 0.5 | 10 | 5.899 | 5.896 | 1.001× |
| 0.7 | 10 | 5.911 | 5.904 | 1.001× |
| 0.9 | 10 | 5.903 | 5.905 | 1.002× |
| 0.95 | 10 | 5.918 | 5.899 | 1.004× |
| 0.99 | 10 | 5.909 | 1.287 | 4.593× |
| 0.99 | 1,000,000 | 5.910 | 1.240 | 4.771× |
| 1.0 | 10 | 1.813 | 1.780 | 1.010× |

The effect varies strongly with the query population. For the input at
zero-based position 50,000, median k=10 times were 5.903 versus 1.088 ms at
threshold 0.9 and 5.913 versus 0.423 ms at threshold 0.95. For this particular
sample the results at threshold 0.99 happened to be the same as at 1.0 for
all ten queries; this does not characterize near-identical non-exact matches.
Unit tests separately check threshold boundaries and non-identical candidates.

Median index creation time was 8.880 s for the baseline and 8.842 s for the
candidate. Median whole-process peak RSS was 529,432,576 and 537,591,808
bytes respectively; this includes Python, input rows and construction and is
not an isolated allocation measurement. The index adds one integer per entry
plus bucket storage once it reaches 4,096 entries. A query uses bucketed random
reads only when the population bound leaves at most 1/16 of entries; other
queries use the sequential scan. This heuristic is based on this workload and
should not be assumed optimal on every machine or fingerprint distribution.

The [raw results](results.json), actual [worker](worker.py) and [driver](driver.py)
are retained; paths need adjustment elsewhere. Input SHA-256
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`
and [provenance](https://github.com/kent-tokyo/chematic/blob/56167ce2c35ce16b47833abd8125eb13b3d9b595/benchmarks/2026-12-08-million-tpsa/README.md).
Baseline wheel SHA-256
`4139e9968726e1f5ffdc7167324b684a797182e502759350ccfbae626f996603`;
candidate wheel SHA-256
`0e2e3aead554e257e201fe3b5c0d1a6d6cbc98595b45385cf236dd65fb747561`.
This one-host, ten-query sample is not a general performance guarantee.

## Comparison with FPSim2 at 0.99

Three additional alternating fresh-process pairs compared this candidate with
FPSim2 0.7.5/RDKit 2026.09.3, using the same million input molecules, ten
queries, and all hits at threshold 0.99. IDs agreed for every query and block;
these particular results were exact fingerprint matches. The first-query
median was 5.521 ms for chematic and 413.519 ms for FPSim2. Across the other
nine queries and three blocks the median was 1.332 ms and 0.360 ms
respectively; the median same-query FPSim2/chematic ratio was 0.278×. This
shows that FPSim2 remained faster on these later calls despite the improvement.
FPSim2 uses one worker and loads its previously built, popcount-sorted HDF5
index; chematic builds its index from the input list. The query timer excludes
both setup operations. First-call initialization, index creation and loading
therefore must not be inferred from the warm query ratio. Scores and API return
types also differ; this comparison checks matching IDs and score tolerance
only for these inputs.

The [comparison results](fpsim2-results.json), [candidate worker](fpsim2-chematic-worker.py),
[FPSim2 worker](fpsim2-worker.py), and [driver](fpsim2-driver.py) retain the
actual local run. The FPSim2 index SHA-256 is
`05876f48db49ae1535a9b711cadf9f60e793546a9829926eebd50b50fa607b92`;
FPSim2 wheel SHA-256 is
`7959b53bb3f4d30ddf0b6be95b73b59d5e5171bb46daae905a815202dde7f561`;
RDKit wheel SHA-256 is
`945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`.
The [earlier 0.7 comparison](https://github.com/kent-tokyo/chematic/pull/1738)
documents how the FPSim2 index was built. Three blocks on one host and ten
queries do not establish universal rankings.
