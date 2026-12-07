# PubChem ten-million-CID similarity comparison

On one Apple M4 host with 16 GiB memory, macOS 27.0.1 and CPython 3.13,
three alternating fresh-process blocks compared in-memory similarity searches
across **10,000,000 PubChem CID records**. The comparison uses a selected
common input, not the first ten million raw rows or ten million guaranteed
distinct structures. The selection and its 949 exclusions are described below.

The source-built chematic baseline is commit `a083410f`; the source-built
candidate contains the pending changes in #1737, #1741 and #1742. FPSim2 is
published 0.7.5 with RDKit 2026.09.3. Each index contains the same ordered
SMILES and RDKit-compatible radius-2, 2,048-bit Morgan fingerprints without
chirality. Ten queries were selected from successive million-row intervals,
each having 20–35 heavy atoms and 40–80 set bits. This is a deliberate small
sample, not random or representative of all chemical searches. Each query
asks for every hit at the threshold. FPSim2 uses one worker; source processes
set `RAYON_NUM_THREADS=1`.

| Tanimoto threshold | Baseline median ms | Candidate median ms | FPSim2 median ms | Paired baseline/candidate | Paired FPSim2/candidate |
|---:|---:|---:|---:|---:|---:|
| 0.7 | 59.213 | 59.211 | 42.311 | 0.999× | 0.715× |
| 0.9 | 59.093 | 59.137 | 15.768 | 0.998× | 0.266× |
| 0.99 | 59.059 | 14.295 | 1.731 | 4.143× | 0.122× |
| 1.0 | 59.132 | 18.995 | 1.728 | 3.126× | 0.090× |

Times are medians of 30 observations, with ratios computed per matching block
and query before taking the median. All-query results include the first call
in each process. At 0.99, the improvement is substantial against this source
baseline, but FPSim2 remains faster for these queries. The measured 0.99
results happened to be identical to the 1.0 results for every query, so this
does not measure a set containing non-identical near matches. At 0.7, hit
counts ranged from 2 to 269; at the other thresholds they ranged from 1 to 6.

First calls include library initialization and cold memory effects. For the
first 0.7 query in each process, median times were 173.04 ms baseline,
171.85 ms candidate and 494.06 ms FPSim2. For the remaining nine 0.7 queries
per process, medians were 59.19, 59.19 and 42.27 ms respectively. Query order
rotated between blocks, so the first query is not always the same molecule.
Separately, unrestricted chematic top-10 search took 124.60 ms baseline and
59.87 ms candidate (2.081× median paired speedup); an equivalent unrestricted
FPSim2 top-10 operation was not measured.

All 120 threshold/query/block comparisons returned the same hit IDs across
all three arms; the maximum source-versus-FPSim2 score difference was
2.87e-8, below the 1e-6 comparison tolerance. Source baseline and candidate
also matched exactly in score and order for all top-10 outputs. The IDs are
zero-based positions in the common input, with FPSim2's one-based IDs
normalized before comparison. RDKit/FPSim2 returns float32 scores and
chematic returns float64. These results check only these queries and
thresholds, not every possible boundary or chemistry operation.
[Raw observations](query-results.json) and [comparison](query-comparison.json)
contain the complete outputs and timings.

## What is timed

A timed call includes query parsing and fingerprint generation, the search and
returning each API's native result. Common ID sorting, numeric conversion and
cross-engine validation are outside the timer. Input reading and index setup
are excluded. The source-index setup medians were 139.18 s and 138.19 s;
they include Python-to-Rust conversion, parsing and fingerprint construction
after the input list was read. FPSim2's median 3.49 s is the **different**
operation of loading an already constructed and sorted HDF5 index, including
file reading. These numbers are not a build-speed comparison.

Whole-process median peak RSS was 4.45 GiB baseline, 4.56 GiB candidate and
2.76 GiB FPSim2. The source arms retain Python input strings and construct
fingerprints, whereas FPSim2 loads a prebuilt index; RSS includes those
process-specific activities and is not an isolated index-memory comparison.
The source processes are sequential, not concurrent, and a rotating arm
order is used. One host and three blocks cannot establish a general ranking.

The FPSim2 index's creation and sort completed, but the as-run builder failed
to serialize a NumPy `int64` in the final metadata step, so **the total
FPSim2 build duration was not recorded**. Rather than infer it, the
[index metadata](fpsim2-index-metadata.json) leaves it null and retains the
[build evidence](fpsim2-build-evidence.txt). A separate verification checked
all 10,000,000 IDs occur exactly once, the full popcount order and every
stored bin, and recomputed the ten measured query fingerprints against the
index. The saved index SHA-256 is
`5508daf921dcb36aebba618074aef5a97efe2d3b6009716acdabddd5369731f3`.
The [verification](fpsim2-index-verification.json) is not a byte-for-byte
recheck of every stored fingerprint. Index binary hashes may differ on a
rebuild.

## Input selection and provenance

On 2026-12-07 UTC, the official PubChem
[CID-SMILES bulk stream](https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/CID-SMILES.gz)
reported Last-Modified 2026-12-07 14:44:34 UTC. We retained its first ten
million rows and a further 100,000; a second pass verified the first ten
million raw CID/SMILES lines had not changed. The first 10,000,949 source
records, ending at CID 11,596,556, were compared row by row between RDKit
2026.09.3 and the pre-fix chematic fingerprint implementation. 949 were
excluded: 215 RDKit input/fingerprint failures, 604 atom-count differences,
and 130 fingerprint differences. Every one of the remaining ten million
records had equal atom counts and normalized 256-byte Morgan fingerprints at
selection time. Their CIDs are strictly increasing, but different CIDs may
represent identical structures. The exclusion makes this benchmark biased
toward cases where the two implementations agree.

The full scanned CID/SMILES prefix SHA-256 is
`1cb968004c9025ce719b958d7156732c6f68b75178443f288be701a131823b45`.
The filtered SMILES lines SHA-256 is
`ec570e69d33b3a74b628ecaddb7430c996c8eedefcdd7c3a57529c35b42d91a1`;
the corresponding little-endian uint32 CID sequence SHA-256 is
`3625fe2d0f3ca83608715007a444a4a964d4f2d17069256cbbd6f1a2cf0619a1`.
The [selection metadata](selection-metadata.json), [source headers](source-headers.txt),
[additional headers](source-extra-headers.txt), [first-prefix metadata](source-first10m.json),
[extra-prefix metadata](source-extra100k.json), and
[complete exclusion list](https://github.com/kent-tokyo/chematic/blob/96df40ffd248eea5db208b199850a18b8eef2cba/benchmarks/2026-12-08-pubchem-hetero-aromaticity/baseline-exclusions.jsonl)
are available (header line endings are normalized). The PubChem URL is mutable and only a prefix was retained; the
recorded hashes detect drift but do not guarantee that the old snapshot will
remain downloadable. The selected query JSON SHA-256 is
`f635fc1bb366922f15c6c8c731daa46b3b30329f9ea3d4b11b5b04d4d7f41245`.

Wheel SHA-256 values: source baseline
`5970183483a0fa3a409833307e5c446953954f34a8c8f08f6798aa486a8a7168`,
source candidate
`0e2e3aead554e257e201fe3b5c0d1a6d6cbc98595b45385cf236dd65fb747561`,
FPSim2 `7959b53bb3f4d30ddf0b6be95b73b59d5e5171bb46daae905a815202dde7f561`,
RDKit `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`.
The candidate wheel was built before format-only/comment-only edits.

## Reproduction

The actual extraction, filtering, merging, query selection, HDF5 verification
and query scripts are retained beside this record. Their `/private/tmp` paths
are machine-specific and must be adjusted. Filtering requires both the pinned
RDKit and chematic wheels; the selection metadata records chunk hashes and
counts. Query selection as run reads the uncompressed common SMILES file.
For the index, [the original builder](fpsim2-builder-as-run.py) contains the
metadata serialization mistake described above. A corrected, non-overwriting
[builder](../../scripts/benchmarks/build_pubchem_fpsim2_index.py) was checked
on 10,000 rows; it uses the same fingerprint and sorted-index operations.
A full build may require multiple GiB of free disk while both unsorted and
sorted files exist; available space was monitored during the original build.

The parameterized [query runner](../../scripts/benchmarks/bench_pubchem_similarity.py)
and [comparator](../../scripts/benchmarks/compare_pubchem_similarity.py) were
smoke-tested on a 10,000-row index with all ten queries and no mismatches.
They implement the same calls as the retained as-run workers but were not the
driver for the full run. For example, after preparing the inputs and wheel
sites:

```sh
python3 scripts/benchmarks/bench_pubchem_similarity.py \
  --corpus common.smi.gz --queries queries.json --h5 fpsim2.h5 \
  --base-site BASE_SITE --candidate-site CANDIDATE_SITE \
  --fpsim2-site FPSIM2_SITE --rdkit-site RDKIT_SITE --output results.json
python3 scripts/benchmarks/compare_pubchem_similarity.py results.json --output comparison.json
```
