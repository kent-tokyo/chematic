# Sequential v4 distance-weight experiment

The experimental wheel used the single-line [patch](experimental.patch) on source commit `3ab17cb25`, changing the force constant for known ETKDG-stage distances from 100 to 1,000. This strengthens both bonded and angle-defining distances; it is not a change proposed for the library. The patch affects compatibility paths too, so the wheel is for this experiment only. Baseline wheel SHA-256: `db1ac0708f8df1e80be20e9e704f6dff005688dd7c77ae7b92448225a226a025`; experimental wheel SHA-256: `4f52868ed561cacc565a1ad8848ffb750d2b59c2e757bfa879a0a95f8c8cfc02`. Both are unreleased macOS arm64 CPython 3.12 builds.

On the same 402 accepted molecules of the [exposed Platinum-derived development set](../2026-12-05-checked-corrected-embedding/README.md), corrected sequential v4 at seed 42 produced one conformer per molecule in both runs. The per-case geometry and stereo checks and experimental RMSD use the unchanged baseline methodology. RDKit outputs in the two saved measurements were identical.

| Measurement | Force constant 100 | Force constant 1,000 |
| --- | ---: | ---: |
| Conformers with external geometry flags | 14/402 | 2/402 |
| RMSD to experimental conformation ≤ 1 Å | 89/402 | 84/402 |
| Specified tetrahedral/double-bond stereo inverted or unassigned | 0/402 | 0/402 |

The two flagged experimental conformers were `F76_3WF8_A` and `FPM_3BFF_C`; both had angle flags. RMSD decreased in 199 molecules and increased in 202 (one unchanged within 1e-6 Å). Neither the 35° angle screen nor an MMFF minimum proves chemical or experimental validity. This exposed set does not estimate holdout performance, and the result is not evidence for changing the default.

On a separate fixed 36-molecule subset of the existing browser corpus, five alternating, warmed, single-threaded rounds gave median embedding times of 143.2 ms and 165.8 ms, respectively: approximately 16% slower with the experimental constant. Each round ran in a fresh process, with molecule parsing and warmup excluded from timing. This is a small macOS measurement, not a general performance guarantee. Raw times, sample indices and wheel checks are in [timing.json](timing.json).

## Ring-junction limitation

The `FPM_3BFF_C` example illustrates a separate upstream bounds limitation. Its three-coordinate SP2 nitrogen belongs to a four- and a five-membered ring. The compatibility algorithm assigns 90° and 108° to the two ring angles, then infers the remaining angle as `360° − 90° − 108° = 162°`, assuming a planar center. The mapped reference angle is 112.6° and its outer-atom distance is 2.383 Å, while the smoothed RDKit-compatible 1–3 bounds are 2.781–2.837 Å. A regression test records both the compatibility bounds and this experimental discrepancy; it does not treat the bounds as chemically correct. The reference derives from one exposed structure, so a general rule for ring junctions requires broader validation.

[results.json.gz](results.json.gz) contains per-record outcomes and input, script, wheel and RDKit library hashes. To reproduce, build the unmodified and patched source separately, then run `scripts/validation/etdg_v4_platinum_development.py` with each wheel and the baseline's pinned archive and split; run `scripts/validation/etdg_v4_distance_weight_timing.py` with the two extracted wheels. Neither published wheels, Linux, runtime across other molecules, nor independent holdout data were evaluated.
