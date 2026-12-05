# Diagnosing Platinum development angle flags

This follow-up investigates the 13 molecules with angle flags after checked embedding in the [previous 402-molecule development measurement](../2026-12-05-checked-corrected-embedding/README.md). Selection uses that result, so this is a targeted, exposed sample and cannot estimate general rescue rates. The same macOS arm64 CPython 3.12.13 local candidate wheel and RDKit 2026.09.3 wheel were used; wheel binaries, archive and split are checked by the script. Reference atom mapping is stereochemistry-aware and indexed atom, bond, aromaticity and formal-charge identity is checked before scoring.

The external screen compares each angle with a UFF reference and flags deviations over 35 degrees; it uses fixed 60/90 degree references for angles in three-/four-membered rings. This is a coarse heuristic, not a validation of experimental geometry. Of 21 flags across the 13 original conformers, 13 angles were at least 170 degrees. Sixteen flagged angles involved only heavy atoms; none of those 16 corresponding angles in the mapped experimental structures exceeded the same reference deviation. No experimental hydrogen angle comparison was made.

| Arm | No bond, angle or close-contact flags | No inverted or unassigned specified stereo | RMSD ≤ 1 Å |
| --- | ---: | ---: | ---: |
| Corrected seed 42 (selected for angle flags) | 0/13 | 13/13 | 1/13 |
| Corrected seed 84 | 12/13 | 13/13 | 3/13 |
| RDKit sequential ET version 4, seed 42 | 4/13 | 13/13 | 1/13 |
| chematic MMFF94, same corrected seed-42 coordinates | 13/13 | 13/13 | 2/13 |
| RDKit MMFF94, same corrected seed-42 coordinates | 13/13 | 13/13 | 2/13 |

Both MMFF minimizers reported convergence within 1,000 iterations on all 13, with maximum differences of 2.9e-13 kcal/mol in initial energy and 1.6e-6 kcal/mol in final energy. They were initialized from exactly the same chematic coordinates. These are fixed-corpus energy comparisons, not a general force-field equivalence claim. Minimization changes coordinates and does not guarantee a closer experimental pose: `F76_3WF8_A`, for example, moved from 0.57 Å to 1.28 Å RMSD. Both the original and minimized stereo are reassigned by RDKit for specified tetrahedral and double-bond labels; this does not establish all types of stereochemistry.

The one molecule still flagged at seed 84, `FPM_3BFF_C`, has a C–N–C angle of 158.8° at seed 42, against 112.6° in its mapped experimental structure. Seeds 84, 126 and 168 also exceed the cutoff. RDKit's seed-42 conformer has 158.7°. Both MMFF minimizations removed the flag. These measurements alone do not establish the underlying cause or prove that minimizing should be the default.

To reproduce, decompress the previous `results.json.gz` into a JSON file, install the pinned candidate and reference wheels, and run `scripts/validation/platinum_angle_diagnostics.py` with `--baseline`, `--archive`, `--split`, `--candidate-wheel`, `--rdkit-wheel` and `--output`. Per-angle atom indices, generated and experimental angles where available, alternate seeds, scores, energies, convergence status and input hashes are retained in [results.json.gz](results.json.gz). The candidate wheel is an unreleased local build and is not a published release; neither Linux nor an independent test set was measured.
