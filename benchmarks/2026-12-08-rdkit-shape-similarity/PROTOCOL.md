# RDKit-compatible grid shape scores: pre-registered check

Written and committed before the held-out sets below were run.

## What is checked

chematic's ports of RDKit 2026.09.3 `rdShapeHelpers` (Python
`chematic.rdkit_shape_tanimoto_dist`, `rdkit_shape_protrude_dist`,
`rdkit_shape_tversky_index`; Rust `chematic_3d::rdkit_shape_*`). Seven
settings per pair: Tanimoto, Protrude, Protrude without reordering,
Tversky (0.3, 0.7), Tanimoto with hydrogens, Tanimoto on a custom grid
(0.4 Å, 4 bits, 2 layers, vdW scale 1.0, step 0.3), and self-Tanimoto.

## Development set (already seen)

`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` rows 0-299 (RDKit
`AddHs` + `EmbedMolecule(randomSeed=0xF00D)`), consecutive pairs. Before this
protocol was written 2 of 297 pairs differed; the cause was the sign of the
principal axes (RDKit's wheels deflate the tridiagonal QR with Eigen 3.3's
test, not Eigen 3.4's). After matching that, all 297 pairs × 7 settings were
identical.

## Held-out sets (not yet run for shapes)

These molecules were used on 2026-12-08 for the 3D descriptor check, but
never for shape work.

* **S1**: `validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf`,
  all 300 records, each moved so its heavy-atom centroid is at the origin
  (`--center`; otherwise ligands from different crystal frames are tens of Å
  apart). Consecutive pairs; orientations stay as deposited.
* **S2**: `validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi`
  rows 0-999, RDKit `AddHs` + `EmbedMolecule(randomSeed=0xF00D)`, not
  centred. Consecutive pairs.

## Procedure

`scripts/benchmarks/bench_rdkit_shape_similarity.py`; RDKit 2026.09.3 from
PyPI, chematic built from the commit under test.

## Pass criterion

Every score in every pair equal to RDKit's (exact float equality). Any
difference is reported as found with its cause; the sets are then used.
