# RDKit-compatible shape alignment: pre-registered check

Written and committed before the held-out sets below were run.

## What is checked

chematic's port of RDKit 2026.09.3 `rdkit.Chem.rdShapeAlign`
(`External/pubchem_shape`, PubChem `pubchem-align3d`): Python
`chematic.rdkit_shape_align` / `rdkit_shape_score`, Rust
`chematic_3d::rdkit_shape_align` / `rdkit_shape_score`, against
`rdShapeAlign.AlignMol(ref, probe, useColors=..., opt_param=...)` (shape
Tanimoto, colour Tanimoto and every coordinate of the aligned probe) and
`rdShapeAlign.ScoreMol` (both scores). Four alignment settings:
`useColors` on/off at `opt_param=1.0`, and `useColors` on at `opt_param` 0.5
and 0.0. Two score settings: `useColors` on/off.

## Development set (already seen)

`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` rows 0-299
(RDKit `AddHs`, one ETKDGv3 conformer, seed 0xF00D, 297 embedded), each
molecule aligned onto the next one (cyclic): 1,188 / 1,188 alignments and
594 / 594 scores equal after the fixes below.

Causes of difference found and fixed during development: the recursive
SMARTS cache of the substructure matcher was keyed by query address, which
a dropped query can reuse (wrong colour features on 11 of 80 pairs); and
RDKit wheels build with Eigen 3.3, whose eigen solver uses its own `hypot`,
an unguarded Wilkinson shift and no early exit on a zero sub-diagonal
(1e-15 coordinate differences on 2 of 297 molecules).

## Held-out sets (not yet used for alignment)

* **A1**: `validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi`
  rows 2000-2999 (never used in this thread).
* **A2**: `validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf`,
  all 300 records (used today for descriptors, grid shapes and TFD, never for
  alignment), read without hydrogens, then RDKit `AddHs`.

One ETKDGv3 conformer per molecule (seed 0xF00D); molecules that fail to
embed are skipped and counted. Pairs as in the development set.

## Procedure

`scripts/benchmarks/bench_rdkit_shape_align.py`; RDKit 2026.09.3 from PyPI,
Python 3.13, chematic built from the commit under test, Linux x86-64.

## Pass criterion

For every pair and setting: both refuse, or both scores and every aligned
coordinate are equal to RDKit's (exact float equality). Any difference is
reported as found with its cause; the sets are then used.
