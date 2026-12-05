# Python sequential v4 with checked MMFF94: development measurement

The Python checked-MMFF ensemble report now accepts `et_version=4`. On the 402 valid molecules in the [earlier exposed Platinum-derived development sample](../2026-12-05-checked-corrected-embedding/README.md), we ran one corrected-gradient sequential Gaussian conformer per molecule at seed 42, then up to 1,000 MMFF94 iterations. The prior single corrected seed-42 embedding provides the paired baseline. Both arms use a locally built macOS arm64 CPython 3.12.13 wheel, not a released wheel; the new wheel SHA-256 is `db1ac0708f8df1e80be20e9e704f6dff005688dd7c77ae7b92448225a226a025`. This exposed development set is not an independent estimate of general performance.

The report returned one conformer per molecule: 401 reported `converged`, and `MB6_4KUV_A` reported `not_converged`. No MMFF setup errors, embedding failures, stereo violations or unevaluable stereo were reported. The table compares the 401 converged cases with their own seed-42 pre-minimization baselines; the unconverged row is excluded from both columns.

| Measurement | Corrected seed 42 | Same seed with checked MMFF94 |
| --- | ---: | ---: |
| External heuristic bond, angle or heavy-contact flags | 14/401 | 1/401 |
| RMSD to experimental conformation ≤ 1 Å | 89/401 | 90/401 |
| RDKit-reassigned specified stereo inverted or unassigned | 0/401 | 0/401 |

The remaining geometry flag was an angle in `GTP_4QG1_B`. Across all 402 returned coordinates, including the unconverged row, RMSD decreased for 200 and increased for 202 relative to their corresponding raw embedding. MMFF convergence and these coarse geometric checks do not establish experimental agreement, nor are MMFF minima necessarily the biologically observed pose. The screen and RMSD mapping are described in the baseline. The 402 accepted baseline records were selected from 404 development inputs; two failed input identity checks.

The [per-case results](results.json.gz) retain reported status and counts, RMSD, external geometry, stereo, input hashes and loaded wheel-library hashes. Reproduce with `scripts/validation/platinum_v4_checked_mmff.py`, the pinned development archive and the compressed baseline report. The reference wheel is RDKit 2026.09.3. This experiment does not measure runtime, Linux, published chematic wheels, or a held-out dataset.
