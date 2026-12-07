# Reuse molecule query graphs, 2026-12-07

A source-build experiment on macOS arm64, CPython 3.13.6, compares main
`a083410f` against the query-cache change in this PR. Each corpus is shuffled
with seed 7 and limited to 1,000 rows. Twenty sequential fresh-process blocks
rotate both builds and RDKit 2025.09.3. Timings below sum calls for the full
query set on already-parsed molecules. They do not include parsing, and query
preparation is paid on its first use. The columns are medians of paired
baseline/candidate ratios with a 10,000-resample bootstrap 95% interval.

| Corpus | Concrete molecule query | With chirality |
|---|---|---|
| RDKit.js 10k slice | 1.161 (1.155–1.167) | 1.194 (1.187–1.198) |
| ChEMBL slice | 1.132 (1.125–1.136) | 1.146 (1.140–1.153) |
| NCI slice | 1.211 (1.207–1.214) | 1.303 (1.296–1.309) |

The runner's arm labels are historical: `chematic-1.2.13` denotes the
baseline source build and `chematic-1.3.1` denotes the modified source build;
both report version 1.3.1. They are not PyPI wheels. Baseline wheel SHA-256
`5970183483a0fa3a409833307e5c446953954f34a8c8f08f6798aa486a8a7168`,
candidate wheel SHA-256
`a7c5ef54f287f29ccd75afb31643c13522af947ab7a9b01503cd2e8958ed20d0`.
The candidate wheel was built before the test and formatting-only additions.

The output arrays from separately captured baseline and candidate workers
were byte-identical after canonical JSON serialization for every supported
operation, including concrete and chiral matches, edits and library search.
Their SHA-256 digests are `992b07d4c73c1334643390f6da6ba0ad15262196c905e4241ee389e273221651`
(RDKit.js), `6e1eddea2f6b322e3e93ed0a8b00366cb61a742a7b66ee1b9bcc85f561ada038`
(ChEMBL), and `aab4e8cdaf9dce0c02f8069f8b18b04e86e735aa885d3df5bf2590767d5a1171`
(NCI). Both chematic builds refused one NCI input and RDKit refused two. The
results do not claim agreement on rows a comparator could not parse.

Raw observations and corpus hashes are in [RDKit.js](frontier-query-cache-trial.json),
[ChEMBL](frontier-query-cache-chembl.json), and [NCI](frontier-query-cache-nci.json).
The query-cache test checks reuse and invalidation after graph edits.

Whole-process peak RSS was separately sampled in ten alternating fresh-process
pairs using [this worker](frontier-query-memory.py), which parses 3,000 ChEMBL
rows and searches three fixed queries. The [raw observations](memory.json)
have medians of 59,424,768 and 59,277,312 bytes for baseline and candidate.
This single-host RSS measurement does not establish that memory never grows.
The new cache retains a query graph per used query and adds one generic cache
slot to molecules that allocate the slot array.
