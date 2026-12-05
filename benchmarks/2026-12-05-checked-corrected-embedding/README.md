# Checked corrected-gradient embedding: development measurement

On macOS arm64, CPython 3.12.13, RDKit 2026.09.3 and a locally built chematic wheel, the Platinum-derived development sample supplied 404 records; two were excluded during input validation, leaving 402 evaluated molecules. This is an exposed development set, not a held-out estimate of general performance. The mirror archive differs from the original distribution; reference structures were checked against the repository exposure manifest as described in the [baseline](../2026-12-05-platinum-sequential-v4/README.md). Both corrected paths used ET version 4 and starting seed 42; the checked path allowed seeds 42 and 84.

| Measurement | Corrected, first successful seed | Checked, up to two seeds |
| --- | ---: | ---: |
| Molecules with coordinates | 402/402 | 402/402 |
| Generated conformers rejected by geometry screen | 0 screened | 1 |
| RMSD to experimental conformation ≤ 1 Å | 89/402 | 88/402 |
| External heuristic geometry flags | 14/402 | 13/402 |
| RDKit-reassigned specified stereo inversions or unassigned labels | 0 | 0 |

The one rejection was `ITB_2NVD_A`: seed 42 had a heavy O–N contact at 1.965 Å (screen threshold 2.048 Å); seed 84 passed the new screen. In the separate external UFF-based heuristic, the first conformer had one heavy-atom contact and three angle flags; the second had neither. Its symmetry-aware heavy-atom RMSD changed from 0.613 Å to 1.205 Å. The remaining 13 flagged checked conformers had angle flags, which the new API does not screen. These results do not establish conformer stability or improved experimental agreement.

The external heuristic compares bond lengths, angles and nonbonded distances with UFF-derived references; the checked API instead uses chematic bond-length references and does not check angles. Both use the documented distance cutoff and exclude pairs separated by at most two bonds. Input exclusions, individual outcomes, source hashes, wheel hashes and measurement conditions are recorded in [results.json.gz](results.json.gz). The candidate wheel is a local build, SHA-256 `bfb25c62cd8eb835689723c2b78c48853afb49185f3951b75548dbb0cdd4c203`; it is not a published release. Reproduce with `scripts/validation/etdg_v4_platinum_development.py --include-checked` and the pinned files described in the baseline.
