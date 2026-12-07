# Early exit for exact fingerprint matches

In a population-sorted index, each population bucket preserves original input
order. At Tanimoto cutoff 1.0 all hits have the same score, so the first `k`
equal fingerprints are already the ordered result. The search now scans only
the query's population bucket and stops once it has `k` matches. This also
handles empty fingerprints and the tie order by original index. If there are
fewer than `k` matches, the full population bucket is scanned. Fingerprint
identity does not guarantee molecular identity.

## ChEMBL input

On one Apple M4, six alternating fresh-process blocks used one million ChEMBL
36 SMILES and ten fixed queries. Both arms used `rdkit_ecfp4`, the sorted
layout and one thread. Median query times include the Python call and result
creation; ratios are medians of same-block, same-query ratios. Ordered-result
hashes agreed for every block and setting.

| Cutoff | k | Before ms | After ms | Paired before/after |
| --- | ---: | ---: | ---: | ---: |
| 0.0 | 10 | 5.9127 | 5.9128 | 1.000× |
| 0.7 | 10 | 4.0752 | 4.0201 | 1.013× |
| 0.9 | 10 | 1.6323 | 1.6173 | 1.013× |
| 0.99 | 10 | 0.1640 | 0.1621 | 1.013× |
| 1.0 | 10 | 0.1730 | 0.1620 | 1.068× |
| 1.0 | 1,000,000 | 0.1672 | 0.1617 | 1.065× |

The unchanged cutoffs also varied by approximately 1%. The
ChEMBL input SHA-256 is
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.

## Artificial, duplicate-heavy input

Ten fixed molecules from the same ChEMBL file were repeated 100,000 times in
interleaved order, for one million records and exactly 100,000 matching
fingerprints per query. Four alternating fresh-process blocks queried those
ten molecules at cutoff 1.0. This deliberately duplicate-heavy input makes
early termination likely and is not representative of a unique-molecule
database. Query medians and paired ratios are calculated as above.

| k | Before ms | After ms | Paired before/after |
| ---: | ---: | ---: | ---: |
| 10 | 0.6926 | 0.0085 | 91.47× |
| 1,000 | 0.7939 | 0.0357 | 22.65× |
| 1,000,000 | 5.4767 | 5.4882 | 0.99× |

All result counts and ordered-result SHA-256 digests matched for every query
and block. Returning all 100,000 matches still requires scanning and creating
all results, explaining the lack of an improvement in the final row. Timing
is specific to this machine and the chosen input and query order.

The baseline and candidate wheel SHA-256 values are
`276d793ff80ab6f904c1efcc2a131d281969e4e3ee438994ca034d7ac4ea5b41` and
`7f5129f12e0dd6a6f6c384f67531fd910b8d30272d0f07a450d274d3e744e0fd`.
The candidate wheel was built before a test-only addition. Raw observations
and as-run scripts are included; their `/private/tmp` paths require the local
input and environments described in the
[prior benchmark](../2026-12-08-sorted-intersection-cutoffs/README.md).

## Ten million filtered PubChem records

The same wheels were compared with FPSim2 0.7.5 / RDKit 2026.09.3 on the
same 10 million filtered PubChem CID records and ten selected queries as the
[previous benchmark](../2026-12-08-sorted-intersection-cutoffs/README.md).
Both chematic arms used population sorting and `rdkit_ecfp4`; FPSim2 loaded
its prebuilt HDF5 index. Searches used one thread and returned all hits for
each cutoff. Three fresh-process blocks rotated the execution order. The first
block was saved before a user-requested interruption; blocks 2 and 3 were run
on resumption using the saved observations. The figures below are medians of
30 timed queries per cutoff, including Python call and result creation; paired
ratios are medians of same-block, same-query ratios. The first query in each
process is included.

| Cutoff | Before ms | After ms | FPSim2 ms | Paired before/after |
| --- | ---: | ---: | ---: | ---: |
| 0.70 | 41.685 | 41.039 | 42.310 | 1.013× |
| 0.90 | 15.513 | 15.290 | 15.544 | 1.014× |
| 0.99 | 1.657 | 1.629 | 1.728 | 1.015× |
| 1.00 | 1.806 | 1.638 | 1.729 | 1.090× |

Separately, cutoff 1.0 with `k=10` took 1.798 ms before and 1.688 ms after,
with a 1.068× paired ratio; FPSim2 was not timed for this limited-output call.
The 120 all-hit query/cutoff/block comparisons returned the same chematic IDs
and scores, and FPSim2 returned the same IDs with maximum score difference
2.87e-8 (tolerance 1e-6). All 30 limited-output comparisons also matched in
ID, score and order. The unchanged non-exact cutoffs varied by 1–2%; the
small FPSim2 differences and this one-host, ten-query sample do not establish
a general winner. All 0.99 hits here were exact fingerprints.

The data comprises distinct CID records, not necessarily distinct structures,
filtered to exclude 949 of the first 10,000,949 records on atom-count or
fingerprint disagreement between the previous chematic source and RDKit. The
queries were selected for 20–35 heavy atoms and 40–80 set bits, so this is a
biased input. The uncompressed SMILES SHA-256 is
`ec570e69d33b3a74b628ecaddb7430c996c8eedefcdd7c3a57529c35b42d91a1`;
the FPSim2 HDF5 SHA-256 is
`5508daf921dcb36aebba618074aef5a97efe2d3b6009716acdabddd5369731f3`.
See the [input record](https://github.com/kent-tokyo/chematic/blob/70b32e2760f7c997ef826ffb2dab0daf02c8bc19/benchmarks/2026-12-08-pubchem-ten-million/README.md)
for selection, provenance, HDF5 validation and its builder metadata exception.

Median index construction excluding input loading was 139.654 s before and
139.718 s after. FPSim2 loaded its already-built index in 3.584 s; these setup
operations are different, and its index build duration was not recorded.
Whole-process peak RSS ranged from 4,787,240,960 to 4,940,496,896 bytes before
and 4,339,089,408 to 5,022,023,680 bytes after, including input and temporary
allocations. The raw observations, comparators, original driver and resume
driver are included, with local paths.
