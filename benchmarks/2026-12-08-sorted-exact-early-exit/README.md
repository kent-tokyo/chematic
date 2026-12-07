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

The unchanged cutoffs also varied by approximately 1%. These measurements do
not establish performance on ten million records or against FPSim2. The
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
