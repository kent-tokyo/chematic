# Isotope mass and abundance data audit

The script compares the checked-in nuclide mass table and natural abundance table against RDKit 2025.09.3 for atomic numbers 1–118 and mass numbers 1–511. These tables were generated from that same RDKit version, so this is a reproduction and completeness check against the source, not independent evidence of scientific accuracy.

All 3,111 RDKit mass entries match exactly, with no missing or extra keys. All 288 positive abundance entries match within 1e-12, with no missing or extra keys. The generated abundance table is from PR #2261.

For an independent data-set comparison, the script also compares masses for the 308 nuclides shared with molmass 2025.11.11. The largest observed difference is 0.000260 Da for Rf-267. The complete per-nuclide differences are in `results.json`. This comparison does not adjudicate which source is correct or validate nuclides outside the overlap. Some molmass entries for radioactive elements use a representative isotope with abundance 1; these must not be interpreted as natural terrestrial abundance.

Recorded environment and table hash are in `results.json`. Run from a checkout with the two exact package versions using `python validation/isotope-data-2026-12-18/compare.py > validation/isotope-data-2026-12-18/results.json`. The result is a source-tree data check, not validation of published packages or API behavior.
