# Fingerprints, descriptors and standardization vs RDKit: pre-registered unseen sets (2026-12-08)

Written and committed before either set below was run with the harness.
During development the harness ran only on the rdkit-js 10k corpus
(`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`; README.md).

## Harness and comparator

`scripts/validation/standardize_fingerprint_rdkit_parity.py` at the commit
that adds this file, wheel built from that commit, RDKit 2026.9.3 from PyPI,
Linux x86-64 GitHub runner. 21 lanes: 10 standardization
(`rdMolStandardize` Cleanup, LargestFragmentChooser, Uncharger,
Fragment/Charge/Isotope/Stereo/Tautomer/Super parent, CanonicalTautomer),
10 fingerprints (Morgan r=2 ECFP4 and FCFP4, atom pair, torsion, RDKit path,
layered, pattern, MACCS, Avalon, ErG) and the 217
`Descriptors.CalcMolDescriptors` values. Comparison rules are in the
harness docstring.

## Sets

- **U1**: every SMILES of
  `validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi` that is
  not in the 10k development corpus (1,992 molecules, drawn from the same
  source as the 10k, salts and metal complexes included). Earlier use:
  only the 3D unseen comparison of 2026-11-30 (embedding, not these lanes).
- **U2**: CCD SMILES of PDB chemical components first released
  **2024-01-01 to 2024-06-30**, fetched at run time by
  `scripts/benchmarks/fetch_ccd_stereo_set.py` (organic elements, one
  fragment, 8-80 heavy atoms). No earlier chematic set used this window.

## Classification (fixed now)

A difference is an `rdkit_defect` only by the mechanical rules in the
harness docstring: RDKit's result for that lane, or RDKit's Cleanup of the
input, changes under one of 20 seeded atom renumberings, is not stable when
its SMILES is read and written again, or (Cleanup) changes the hydrogen
count of the input. Every other difference, every chematic error where RDKit
returns a result, and every SMILES chematic cannot read is a `mismatch`.

## Pass condition (fixed before any result)

For U1 and U2 separately: **zero `mismatch` in every lane.** `rdkit_defect`
rows are listed in the result with RDKit's and chematic's outputs. Run once;
any failure is published as is.
