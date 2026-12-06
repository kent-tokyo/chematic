# CXSMILES coordinate and wavy-bond probe

The first 24 identity-mismatch rows from the exposed 400-row 3D MOL2
comparison in PR #1658 were used as development inputs. RDKit 2026.09.3
normalized each SMILES, generated a 3D conformer with seed 42, and emitted
noncanonical CXSMILES. The probe then selected available single bonds as
wavy markers for unspecified tetrahedral centers. It first required RDKit to
read the generated CXSMILES back to the source canonical isomeric SMILES.
This input-generation check failed for seven rows; embedding failed for one.
They were not passed to chematic.

For the remaining 16 rows, a local macOS arm64 CPython 3.13 source debug
build of chematic normalized the CXSMILES. RDKit read back all 16 with the
same canonical isomeric SMILES, one conformer, and zero coordinate difference
at the precision of the RDKit-generated CX input under a chirality-aware graph
mapping. None of these 16 had `wU` or `wD` wedge fields. A separate Python
regression test checks one hand-selected case with both a specified and an
unspecified tetrahedral center, including a `wU` wedge and a `w` wave.

These are exposed, selected inputs, not an independent holdout or a 16/24
success-rate claim for the chematic normalizer. RDKit produced and read the
CXSMILES; the probe does not establish compatibility with another toolkit,
clinical or experimental geometry, automatic wave assignment, or MOL2
conversion. All statuses, selected indices, hashes and timings are recorded in
`result.json`; the timing values are not controlled performance measurements.

With the corpus from this repository, RDKit and the desired source wheel
installed, obtain `full400.json` from PR #1658 and run:

```sh
python benchmarks/2026-12-07-cx-wedge-coordinates/probe.py \
  --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi \
  --triage /path/to/full400.json --output /tmp/cx-probe.json
```
