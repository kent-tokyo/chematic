# Exploratory three-way comparison against 300 PDB ligand poses

This experiment reuses the **exposed** `pdb-ligands-2016h1-v7.sdf` and its
[manifest](../../validation/benchmark_corpora/pdb-ligands-2016h1-v7.manifest.json).
The prior [v7 protocol](../2026-12-16-3d-pdb-holdout-v7/PROTOCOL.md) describes
its X-ray resolution and graph-selection criteria. It is not a fresh holdout.
The source SDF SHA-256 is
`fc322151a9a0b7cfd10d234313511e6023684aa8b0e76bedc5ad034a28188549`;
`select_inputs.py` serializes each record's canonical isomeric SMILES and name
in source order and verifies the SMILES round trip. Its output `input.json`
SHA-256 is `d929c10bcee5a36a693e8742663dd84928b41e95b63329329fa912501d2f6cc5`.
Each worker checks name and isomeric graph against the crystal record.

RDKit 2025.09.3, sci-form 3.3.0 and an unreleased Chematic 1.3.9 wheel built
from commit `3d42552c7` each attempt one unoptimized conformer from SMILES,
seed 42. The Chematic wheel SHA-256 is
`6beb05151a591909f27f18e3218a05b6b41a566bbd51df97b7846949712fd467`.
RDKit uses ETKDGv2, Chematic its RDKit-style embedding with macrocycle options
disabled, and sci-form its default embed; the settings are not proven
algorithmically equivalent. Four workers run batches of 25 with a 180-second
batch timeout. Timings do not support a performance ranking.

The output graph and coordinate checks and their limitations are described in
the [5,000-molecule experiment](../2026-12-18-sci-form-exposed5000/README.md).
In particular, RDKit normalizes aromatic and Kekule bond forms, Chematic's
indexed formal charges are checked, and sci-form's charges are not independently
checked. Each accepted heavy-atom conformer is compared to the crystal ligand
using RDKit `GetBestRMS`, including its atom matching and symmetry handling.
Input and output stereo labels are also checked through RDKit; this is not an
independent stereo oracle. Experimental poses are not necessarily the only
valid low-energy conformers. One unoptimized sample does not measure ensemble
coverage or top-5/top-10 recovery, and no accuracy claim generalizes beyond
this corpus and configuration.

Reproduce with the pinned wheel and packages:

```sh
python select_inputs.py > input.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python compare.py > results.json
```

Workers suppress stderr and native stdout; batch failures are recorded. Results
are retained in `results.json.gz`.

## Observed results

All 12 batches returned, covering 300 unique records. All three methods passed
the graph and coordinate checks for the same 299 ligands. All failed to embed
`5ET3_60C` (ID 7). Each of the 299 accepted outputs yielded a crystal RMSD;
100 RDKit, 103 Chematic and 102 sci-form outputs were within 1 Å. Median
RMSDs were 1.373, 1.381 and 1.386 Å respectively. These are descriptive counts
of one unoptimized sample per method, not ensemble recovery rates.

For each method, all 324 specified centers and 32 specified E/Z bonds in the
accepted outputs matched RDKit's geometry-derived labels, with none unassigned.
No accepted structure had a nonbonded heavy-atom pair below 0.5 Å. These checks
are limited to the specified labels and extreme overlaps.

The uncompressed `results.json.gz` SHA-256 is `30a61c5daf35286dafe1c230427b64b73101bf733221aab26eb62005b0aae489`.
