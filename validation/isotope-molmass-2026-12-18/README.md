# Isotope envelope comparison with molmass

This exploratory comparison uses 100 distinct PDB-derived SMILES already used in the 3D holdout v7 record. It is not a new holdout. Selection is the first 100 single-fragment, unlabeled molecules with at most 20 heavy atoms containing only C, N, O, F, S and Cl. The fixed inputs and their SHA-256 are recorded in `cases.json` and `results.json`.

For each molecule, chematic's formula is checked against RDKit 2025.09.3. Molmass 2025.11.11 computes a low-resolution neutral isotope envelope from that formula. Chematic computes the checked distribution at zero resolution and groups exact-mass peaks by their nearest integer mass. The reference is already grouped by isotope mass number. This nearest-integer assignment is suitable only while the mass defect stays within half a dalton; these small formulas are the scope of this comparison. The script compares centroids and base-peak-normalized intensities for reference peaks at least 0.01% of its base peak.

All 100 formulas matched RDKit and all 100 computations completed without the million-peak limit. No selected reference peak was missing. The largest centroid difference was 0.001115 Da and the largest absolute difference in normalized intensity was 0.000935. These are observations, not pass/fail thresholds. Differences can reflect isotope masses, abundances and numerical approximations from the respective data sets. They require separate investigation before a general accuracy claim.

The candidate was a local CPython 3.13 macOS arm64 wheel from commit `c69c8ae2b` (PR #2270), SHA-256 `e82b984c4f6a0d918d68f2113f833c91af9ca29910d7f8994e1fc1c2b0172668`. It identifies as chematic 1.3.9 but contains unreleased changes. Per-molecule results and environment details are in `results.json`.

Run `python compare.py > results.json` with the pinned versions. This comparison does not validate isotope labels, ions, unsupported or radioactive elements, larger mass defects, complete reference data provenance, peak pruning, or output beyond the specified threshold.
