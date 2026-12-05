# Near-linear aromatic carbon checked-MMFF retry

This development probe tests a bounded repair of neutral aromatic carbon with two aromatic bonds and one single bond. A retry is available only when the existing `repair_mmff_iters` option is positive and the initial checked minimization is unfinished. It perturbs a nearly linear center by 0.02 Å and keeps the retry only if the existing convergence, final-gradient, energy and declared-stereo checks pass. Other carbon types and the default zero-retry path are not changed. This is a geometry-recovery heuristic, not a guarantee of chemical validity or experimental accuracy.

## Data and results

The fixed input has 402 RDKit 2026.09.3 ETKDGv3 seed-42 geometries from the previously exposed 404-record Platinum development split. Two records failed earlier input-identity checks. The mirrored source archive's decompressed hash differs from the original archive recorded by the split; indexed names and canonical graphs were checked, but reference-coordinate identity with the original archive was not independently verified. This is not a holdout. The saved input includes indexed SMILES and generated atom-ordered coordinates, not the protein-bound reference coordinates.

On one macOS arm64 host with CPython 3.13.6 and `RAYON_NUM_THREADS=1`, both local release wheels processed all 402 rows with no API errors. The parent is #1555 commit `a675658aa1669965f0b147be44b62475344c4bed`; the candidate adds this PR. Each ran 500 MMFF iterations followed by an optional 500-iteration repair. The full checked reports were identical in 401 rows. One input, `775_5BWV_A` (index 983), changed from `not_converged` to `converged`: actual MMFF94 energy decreased from 243.0760226290 to 63.6602879959 kcal/mol, and the candidate's largest absolute final gradient component was 0.0015123 kcal/mol/Å. The source's near-linear aromatic carbon angle was 179.99698°. A separate pinned-RDKit check of its repaired coordinates found no flag under the repository's UFF-based heuristic screen; symmetry-aware heavy-atom RMSD to the mirrored protein-bound pose changed from 1.4432 to 1.1344 Å. Those two numbers compare one conformer from each path and depend on the mirror and matching rules above.

The 402-case comparison establishes no population prevalence or general quality improvement. RDKit 2026.09.3's own minimizer returned status 0 on the starting witness despite a fresh maximum gradient of 9022.17 kcal/mol/Å; this is an observed behavior of one pinned wheel and input, not a claim about other RDKit versions or optimizers. The new repair does not modify the RDKit-compatible unchecked APIs.

The uncompressed input SHA-256 is `0c475a10c5141f1fdf712f75a9832e387910c71ad7557afea0fe7118076d6c73`; uncompressed parent and candidate result hashes are `7427d5b6330319761a6a0783a63e0d7b619a4af59a43bd58ad7d6236ab1edc92` and `2785ad8e89342997831a037ab4ae4ae74c73e20550c0e70e56b12ff0a8312e1d`. Their respective local wheel hashes are `e876d0f3bbc67d3b7ede1db1a3e56fe705a89fb016861547e9dd7fe161010213` and `b3fa5f653a3cf94945fc13e0feb3b16f22eec2c001a45a2aaee01129821ff69e`. Both were built with `CARGO_PROFILE_RELEASE_LTO=false`. The uncompressed records retain every coordinate, status, energy, error and rejection count.

## Rigid-rotation probe

For the same witness, 24 proper axis-permutation rotations and a translation were tested on this host. The earlier fixed-world-axis candidate converged in all 24 but reached two energy ranges, 63.6603 and 64.8880 kcal/mol. The current candidate uses the third ligand to set the perturbation direction; all 24 converged with energies 63.6602879594–63.6602879743 kcal/mol and maximum absolute gradient components at most 0.001083 kcal/mol/Å. This is one molecule and does not establish general rotational invariance. If the third ligand is also nearly collinear, this carbon perturbation is skipped.

`fixed-axis-candidate.json.gz` and `fixed-axis-rotation-results.json.gz` preserve the earlier candidate results; its wheel SHA-256 was `6c504c59b3af15c0a47c0ab10202ecaa5581fa6ae6806edc24b2b5219b58383b`. `fixed-axis-rotation-audit.py` preserves the original host-specific audit; use the portable script below for reproduction. The uncompressed current rotation result SHA-256 is `01406b3235a7f7a8dd41c562bdb50c2643c072419ea2a64b26b10511577eda20`.

## Reproduction

Build and extract a CPython 3.13 wheel from each source revision, using the same profile and host. Set `PYTHONPATH` to the extracted wheel directory and set `WHEEL` to its wheel file. From the repository root:

```sh
RAYON_NUM_THREADS=1 "$PYTHON" scripts/validation/aromatic_carbon_repair_audit.py \
  --input benchmarks/2026-12-05-aromatic-carbon-repair/input.json.gz \
  --wheel "$WHEEL" --output /tmp/repair-results.json
```

The script checks the loaded native extension against the specified wheel, verifies unique input IDs and records setup errors instead of discarding inputs. Exact floating-point behavior may vary across architectures. The source audit was run on the complete supplied input, not a sealed dataset or a performance benchmark.

For the rotation probe, with the same environment and wheel:

```sh
RAYON_NUM_THREADS=1 "$PYTHON" scripts/validation/aromatic_carbon_rotation_audit.py \
  --fixture crates/chematic-3d/tests/fixtures/mmff-checked-stale-energy.json \
  --wheel "$WHEEL" --output /tmp/rotation-results.json
```
