# Isotope envelopes with RDKit and NUBASE2020 masses versus molmass

This is an exposed-set comparison, not a new holdout. It reuses the fixed
[100 PDB-derived molecules](../isotope-molmass-2026-12-18/README.md) from the
earlier comparison: single-fragment, unlabeled, at most 20 heavy atoms, and
limited to C, H, N, O, F, S and Cl. It compares the local Python wheel with
molmass 2025.11.11, using RDKit 2025.09.3 to cross-check each formula.
Molmass is a separate implementation, but its underlying isotope data may
share sources with the compared tables; this is not independent experimental
validation. NUBASE2020 is a historical evaluation, not the newest one.

For each formula, Chematic's checked zero-resolution peaks are grouped by
rounded nominal mass and intensity-weighted centroid, with a one-million-peak
limit. The reference is molmass's nominal-mass spectrum, retaining reference
peaks at least 0.01% of its base peak. Nearest-integer grouping is an
assumption for this restricted corpus, not a general isotope assignment rule.
Both Chematic runs use identical RDKit-compatible natural abundances; only
their mass source changes. The comparison is neutral and does not include
instrument response, ionization or charge corrections.

## Observations

All 100 formula checks and both calculations completed. There were 459
reference peaks above the threshold, with no missing nominal peak in either
run. Errors below are absolute differences from molmass, not certified
uncertainties or pass/fail thresholds.

| Mass source | Median centroid difference | Mean centroid difference | Largest centroid difference | Largest normalized-intensity difference |
| --- | ---: | ---: | ---: | ---: |
| RDKit-compatible | 0.000003903 Da | 0.000042571 Da | 0.001114714 Da | 0.000934366 |
| NUBASE2020 | 0.000004230 Da | 0.000042699 Da | 0.001114695 Da | 0.000934366 |

Of the 459 paired peaks, 235 have a smaller absolute centroid difference with
NUBASE and 224 a larger one. The two calculations use the same abundance
fractions, so their normalized intensities are identical. Peaks within the
same molecule are correlated; these counts are descriptive, not a statistical
test. This set does not show a consistent improvement from changing the mass
source alone.

The largest difference for both runs is the nominal-170 peak of `5ENB_5Q5`
(`C8H10N2S`): approximately -0.0011147 Da. The pinned packages use different
natural abundance fractions; for example RDKit's S-36 fraction is 0.0002 and
molmass's is 0.0001. These differences can affect peak intensities and weighted
centroids, but this observation does not by itself quantify their individual
contribution to that peak. Both packages' abundance tables for the corpus
elements and every compared peak are retained in `results.json`.

The tested development wheel identifies as Chematic 1.3.9 but contains
unreleased #2362 changes. Its SHA-256 is
`3f0c13adba176cd18fdcb47b61d87002f030ae585b6f6193d9b2d2c57d89f93f`.
The script verifies the imported native extension against the wheel and
records both hashes, input hash and versions. This comparison does not cover
explicitly labeled isotopes, elements without natural abundances, radioactive
nuclides, approximate pruning, published distributions or independent
experimental spectra. In particular it does not test calcium-52, where the
mass tables differ much more.

## Reproduce

Install the exact development wheel plus molmass 2025.11.11 and RDKit
2025.09.3 in an isolated Python environment, then run:

```sh
python validation/isotope-nubase-molmass-2026-12/compare.py --wheel /path/to/chematic.whl > result.json
```

The JSON includes host and Python metadata, so byte-for-byte reproduction
requires the same environment. A second run on the recorded host produced
identical output.
