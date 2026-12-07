# Minimum intersection cutoff for population-sorted search

For each population group, calculate the minimum intersection that can pass a
positive Tanimoto cutoff once. Candidates with fewer common bits are rejected
before division; passing scores retain the same f64 computation and ranking.
The calculation uses the same f64 division as the final score, including at
inclusive cutoff boundaries. Zero-cutoff and exact-match searches retain their
existing scoring paths.

## Measurement

On one Apple M4, 1 million ChEMBL 36 SMILES records and 10 fixed queries, six
alternating fresh-process blocks compared the population-sorted index from
[the earlier benchmark](../2026-12-08-population-sorted-search/README.md)
against this change. Both arms used `rdkit_ecfp4` and one thread. Table times
are medians of all 60 timed queries per condition, including Python call and
result creation. Speedup is the median of same-block, same-query ratios. `k`
limits the returned results; 1,000,000 accommodates all hits in this sample.

| Cutoff | k | Before ms | After ms | Paired speedup |
| --- | ---: | ---: | ---: | ---: |
| 0.00 | 10 | 6.0196 | 5.9141 | 1.018× |
| 0.70 | 10 | 4.6431 | 4.0824 | 1.140× |
| 0.70 | 1,000,000 | 4.6307 | 4.0838 | 1.136× |
| 0.90 | 10 | 1.8660 | 1.6371 | 1.138× |
| 0.90 | 1,000,000 | 1.8582 | 1.6344 | 1.137× |
| 0.99 | 10 | 0.1851 | 0.1642 | 1.132× |
| 0.99 | 1,000,000 | 0.1846 | 0.1624 | 1.132× |
| 1.00 | 10 | 0.1789 | 0.1733 | 1.042× |
| 1.00 | 1,000,000 | 0.1650 | 0.1693 | 0.960× |

Ordered-result hashes and per-query hit counts matched in all paired runs.
The unchanged zero and exact-cutoff paths show run-to-run differences; the
1.00/all-hits case was about 4% slower by the paired ratio. At 0.99 these
queries returned only exact fingerprint matches, so that timing is not evidence
about non-identical near hits. The Rust tests compare results at and immediately
around score boundaries, including non-identical and empty fingerprints.
One machine and ten queries are insufficient for a general performance claim.


The input SHA-256 is
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.
The baseline and candidate wheel SHA-256 values are
`92ad73c3c0178a54a5bb41a47f98450298fb4ddc37f276c4bc0bd44a13a78ad5` and
`276d793ff80ab6f904c1efcc2a131d281969e4e3ee438994ca034d7ac4ea5b41`.
The candidate wheel was built before test-only additions. Raw observations and
the as-run scripts are included; their `/private/tmp` paths require the local
inputs and environments described in the earlier benchmark.

## Ten million filtered PubChem records

The same two wheels were measured on 10 million PubChem CID records against
FPSim2 0.7.5 with RDKit 2026.09.3. Both chematic indexes used the sorted layout;
FPSim2 loaded a prebuilt sorted HDF5 file. All searches used one thread and
RDKit-compatible 2048-bit Morgan fingerprints, returning all hits. Three
fresh-process blocks rotated the run order, using the same ten queries and
cutoffs in every block. The first query in each process is included. The
medians cover 30 queries per cutoff; the speedup is the median paired ratio.

| Cutoff | Before ms | After ms | FPSim2 ms | Paired before/after |
| --- | ---: | ---: | ---: | ---: |
| 0.70 | 47.275 | 41.704 | 42.447 | 1.134× |
| 0.90 | 17.617 | 15.497 | 15.591 | 1.133× |
| 0.99 | 1.874 | 1.655 | 1.729 | 1.134× |
| 1.00 | 1.679 | 1.752 | 1.720 | 0.954× |

All 120 query/cutoff/block comparisons returned identical chematic IDs and
scores, and the same IDs as FPSim2; its maximum score difference was 2.87e-8
(tolerance 1e-6). The chematic top-10 outputs also matched. Median top-10
search times were 59.909 ms before and 59.038 ms after. The 1.00 cutoff was
about 4.6% slower by the paired ratio; this is a tradeoff even though its
logical exact-match path is unchanged. The 0.99 hits in this selected sample
were all exact fingerprints. The differences against FPSim2 are small,
particularly at 0.7 and 0.9, and do not establish a general winner.

The dataset contains 10 million distinct CID records, not necessarily unique
structures, selected by excluding 949 of the first 10,000,949 records for
which chematic and RDKit did not agree on atom counts and fingerprints. The
10 queries were selected for 20–35 heavy atoms and 40–80 set bits. This is a
biased sample on one host. The SMILES SHA-256 is
`ec570e69d33b3a74b628ecaddb7430c996c8eedefcdd7c3a57529c35b42d91a1`;
the FPSim2 HDF5 SHA-256 is
`5508daf921dcb36aebba618074aef5a97efe2d3b6009716acdabddd5369731f3`.
The earlier [PubChem input record](https://github.com/kent-tokyo/chematic/blob/70b32e2760f7c997ef826ffb2dab0daf02c8bc19/benchmarks/2026-12-08-pubchem-ten-million/README.md)
contains provenance, filtering and index validation, including the index
builder's metadata exception.

Median index construction excluding input loading was 139.747 s before and
139.917 s after. FPSim2 took 3.569 s to load an already-built index; these
measure different setup operations, and its index build time was not recorded.
Whole-process high-water RSS varied from 4,218,028,032 to 5,012,144,128 bytes
before and 3,478,028,288 to 5,022,056,448 bytes after, including input and
transient allocations; it is not an isolated index-size comparison. Raw
observations, comparator and as-run scripts are included, with local paths.
