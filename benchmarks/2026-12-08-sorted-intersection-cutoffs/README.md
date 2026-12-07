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
This change was not measured on 10 million records or against FPSim2.

The input SHA-256 is
`9ef5a21195bcf0f4482047941406a9c7ce720079c503de711dd3f0559556d4f1`.
The baseline and candidate wheel SHA-256 values are
`92ad73c3c0178a54a5bb41a47f98450298fb4ddc37f276c4bc0bd44a13a78ad5` and
`276d793ff80ab6f904c1efcc2a131d281969e4e3ee438994ca034d7ac4ea5b41`.
The candidate wheel was built before test-only additions. Raw observations and
the as-run scripts are included; their `/private/tmp` paths require the local
inputs and environments described in the earlier benchmark.
