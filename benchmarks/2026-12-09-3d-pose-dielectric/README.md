# MMFF94 dielectric model and crystal-pose recovery (development, 2026-12-09)

Question: can the first conformers of a compact ensemble get closer to
experimental ligand poses by changing only the electrostatics used to minimize
and rank them? Gas-phase MMFF94 (constant ε = 1) favours conformers folded onto
intramolecular hydrogen bonds and salt bridges that a binding site breaks.

Sets: [`pdb-recent-ligands-2026h2-v1`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.manifest.json)
(development; 298 scored) and
[`pdb-recent-ligands-2026h2-v2`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.manifest.json)
(check; 298 scored). Both were scored before, so this is development evidence.
The decisive comparison is the pre-registered
[holdout v3](../2026-12-09-3d-pdb-holdout-v3/PROTOCOL.md).

## RDKit only (setting chosen here)

[`bench_3d_pose_dielectric_rdkit.py`](../../scripts/benchmarks/bench_3d_pose_dielectric_rdkit.py),
RDKit 2026.9.3, 50 ETKDGv3 conformers (seed 42), MMFF94 2000 iterations under
each setting, energy order with 1.0 Å pruning, cloud Linux x86-64. Ligands
with a conformer ≤ 1 Å among the first k (`keep` = ranked by the same setting):

| Setting (v1) | top-1 | top-5 | top-10 | all 50 |
|---|---:|---:|---:|---:|
| constant ε = 1 (RDKit default) | 87 | 180 | 201 | 233 |
| constant ε = 4 | 87 | 191 | 215 | 244 |
| distance ε = 1r | 84 | 186 | 207 | 240 |
| distance ε = 2r | 85 | 190 | 214 | 245 |
| **distance ε = 4r** | **90** | **185** | **212** | **244** |
| distance ε = 8r | 90 | 182 | 210 | 240 |
| no electrostatics | 95 | 185 | 211 | 243 |

Every screened setting beats ε = 1 at top-5/top-10; top-1 differences are
within a few ligands. ε = 4r (the usual choice for implicit screening, and
RDKit's own `DISTANCE` model) was kept without further tuning. On v2:

| Setting (v2) | top-1 | top-5 | top-10 | all 50 |
|---|---:|---:|---:|---:|
| constant ε = 1 | 87 | 190 | 204 | 240 |
| distance ε = 4r | 96 | 191 | 215 | 241 |

Full tables: [v1](v1-rdkit-settings.md), [v2](v2-rdkit-settings.md).
For reference, RDKit recipes on the same sets from earlier records
(500 MMFF iterations; ≤ 1 Å at top-1/5/10): `EmbedMultipleConfs` seed order
80/152/183 (v1) and 68/155/184 (v2); lowest energy first 88/130/161 and
87/135/164; `pruneRmsThresh=1.0` + 10 lowest 88/165/187 and 92/168/191.

## chematic implementation

`compact_conformer_ensemble(dielectric="distance")` (built from this branch,
[`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py),
500 iterations) on v2 reproduces the RDKit prototype: top-1 96, top-5 190,
top-10 215 against 87/190/204 for the constant-dielectric compact ensemble, at
the same cost (median 1.28 s vs 1.33 s per molecule, 3 parallel jobs).
[Summary](v2-chematic-summary.md).

`RdkitMmffField::set_distance_dependent_dielectric` matches RDKit 2026.09.3
energy and gradient (1e-11 relative) on the seven molecules of
`validation/openbabel_issues/mmff-distance-dielectric/` and its minimized
coordinates for four flexible polar molecules
(`crates/chematic-ff/tests/mmff_distance_dielectric.rs`).
