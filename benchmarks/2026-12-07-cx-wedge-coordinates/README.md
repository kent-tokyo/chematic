# CXSMILES coordinate and wavy-bond probe

The 132 identity-mismatch rows from the exposed 400-row 3D MOL2 comparison
in PR #1658 were used as development inputs. RDKit 2026.09.3 normalized each
SMILES, generated a 3D conformer with seed 42, and emitted noncanonical
CXSMILES. The probe searched for valid CX bond indices for each unspecified
tetrahedral atom and tried at most 256 combinations of wavy markers. CX bond
indices can differ from RDKit's post-parse graph bond indices, especially for
ring closures. The wavy annotations encode explicit unknown stereo, which is
not identical metadata to an unmarked unspecified input. The complete marked
input had to read back in RDKit with the source canonical isomeric SMILES
before it was passed to chematic.

Of the 132 rows, 12 exceeded the 45-heavy-atom limit or could not be parsed,
nine failed embedding, and eight had unspecified stereo types outside this
probe's tetrahedral-only selection. For the remaining 103 rows, a local
macOS arm64 CPython 3.13 source debug build normalized the generated CXSMILES.
RDKit read all 103 back with the same canonical isomeric SMILES and one
conformer; a chirality-aware graph mapping found zero coordinate difference at
the precision of the generated CX text. Twenty-seven of those inputs had
`wU` or `wD` wedge fields. A separate Python regression test checks one
hand-selected molecule with both a specified and an unspecified tetrahedral
center, including a `wU` wedge and a `w` wave.

A second development probe (`--and-group`) adds one AND group containing all
configured tetrahedral centers to the 103 valid inputs. Seventy-six had no
configured center and were excluded from this second comparison. All 27
remaining molecules (11 with one group member and 16 with two to five) were
normalized and read back by RDKit with equal canonical CXSMILES, including
the group, coordinates and waves. These are constructed groups, not measured
substance mixtures or evidence about other group types or readers.

These are exposed, selected inputs, not an independent holdout or a 103/132
success-rate claim for the chematic normalizer. RDKit produced and read the
CXSMILES; the probe does not establish compatibility with another toolkit,
experimental geometry, automatic wave assignment, or MOL2 conversion. All
statuses, selected indices, hashes and timings are recorded in `result.json`
and `and-group.json`; timing values are not controlled performance measurements.

With the corpus from this repository, RDKit 2026.09.3 and the desired source
wheel installed, obtain `full400.json` from PR #1658 and run:

```sh
python benchmarks/2026-12-07-cx-wedge-coordinates/probe.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi \
  --triage /path/to/full400.json --output /tmp/cx-probe.json
# Add --and-group and choose a second output path for the group probe.
```
