# Isotope-labeled envelopes against molmass

This exposed-set comparison extends the [unlabeled 100-molecule study](../isotope-nubase-molmass-2026-12/README.md).
It labels one atom in each of the same 100 PDB-derived molecules; it is not an
independent holdout. `select_cases.py` uses RDKit 2025.09.3, adds explicit
hydrogens, and selects the first eligible atom among the least-used isotope
classes (ties by atomic number, mass number, then atom index). The six labels
are ²H, ¹³C, ¹⁵N, ¹⁸O, ³⁴S and ³⁷Cl. Their case counts are 18, 18, 18, 18,
17 and 11 respectively. This selection was made for coverage rather than
representativeness; only one label is applied to each molecule.

For each labeled SMILES, Chematic's isotope-aware molecular formula is checked
against RDKit's formula after parsing both with molmass. Chematic's zero-resolution
envelope, using each of its RDKit-compatible and NUBASE2020 mass sources with
the same natural abundances, is grouped by rounded nominal mass. Each centroid
is intensity weighted and each intensity is normalized to the largest peak.
The reference is molmass 2025.11.11; reference peaks at least 0.01% of the
reference base peak are compared. Nearest-integer grouping is an assumption
for this restricted corpus, not a general isotope assignment method. Masses are
neutral; there is no ionization, charge or instrument response model.

## Observations

All 100 formulas agreed and both source calculations completed. All 426
reference peaks above the threshold had matching nominal-mass bins. Differences
are absolute differences from molmass, not certified error bounds:

| Chematic mass source | Median centroid difference | Mean centroid difference | Maximum centroid difference | Maximum normalized intensity difference |
| --- | ---: | ---: | ---: | ---: |
| RDKit-compatible | 0.000002637 Da | 0.000016709 Da | 0.000848933 Da | 0.000930879 |
| NUBASE2020 | 0.000003043 Da | 0.000016900 Da | 0.000849126 Da | 0.000930879 |

For both sources the largest centroid difference was the nominal-206 peak of
`5E3D_5JL` (³⁴S-labeled). Both Chematic modes use identical abundance fractions,
so their normalized intensities were identical. Molmass's underlying isotope
data can share sources with Chematic's tables, and abundance differences can
affect centroids as well as intensities; this is not experimental validation.
The case list, each compared peak and package hashes are retained in JSON.
No conclusions follow for other molecules, multiple labels, charged species,
unstable isotopes, approximate pruning or instrument spectra. In particular,
molmass's table rejects calcium-52, so this comparison does not validate the
large calcium-52 mass difference discussed in the earlier study.

The tested local development wheel identifies as 1.3.9 and includes unreleased
#2362 changes. Its SHA-256 is
`3f0c13adba176cd18fdcb47b61d87002f030ae585b6f6193d9b2d2c57d89f93f`.
The script checks the imported extension against the wheel; the test is not of
a published package. `cases.json` SHA-256 is
`22a0730cf0d838b9047e613f535e5944f83882937d71163416ff6c8ca6ea0192`.

## Reproduce

With the stated versions and wheel installed:

```sh
python validation/isotope-labeled-2026-12/select_cases.py > /tmp/labeled-cases.json
cmp /tmp/labeled-cases.json validation/isotope-labeled-2026-12/cases.json
python validation/isotope-labeled-2026-12/compare.py --wheel /path/to/chematic.whl > /tmp/labeled-results.json
```

The result includes Python and host metadata. A second run on the recorded host
produced identical JSON. The comparison exits nonzero if a case fails or a
reference peak has no corresponding bin; no tolerance-based pass/fail claim is
made for observed nonzero differences.
