# 3D conformers vs RDKit on unseen PDB ligands (2026-12-06)

Question: on ligands that no chematic or RDKit development work can have
seen, how close do chematic's conformers come to experimental poses compared
with RDKit 2026.09.3, and how fast?

## Data

[`pdb-recent-ligands-2026h2-v1.sdf`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf)
([manifest](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.manifest.json)),
built by [`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
on 2026-12-05: 300 PDB chemical components first released on or after
2026-06-01 (1,768 found), each from its best-resolution X-ray entry
(≤ 2.0 Å), organic elements only, 8–80 heavy atoms (median 22), bond orders
from the CCD. Components were visited in a fixed hash order; instances whose
atoms did not match the CCD graph were skipped. Platinum and PoseBusters are
already exposed in this repository, so they could not serve here.

Each molecule is embedded from its SMILES alone; the crystal pose is used only
for scoring (symmetry-aware heavy-atom RMSD, `rdMolAlign.GetBestRMS`).

## Arms

Seed 42, one thread, MMFF94 500 iterations (UFF where MMFF94 cannot type).

| Arm | What |
|---|---|
| `rdkit-v3` | RDKit `EmbedMultipleConfs(50, ETKDGv3())` + MMFF94 |
| `rdkit-v4` | same with RDKit `ETKDGv4()` |
| `rdkit-v3-prune10` | RDKit recipe: ETKDGv3 with `pruneRmsThresh=1.0` while embedding, MMFF94, keep the 10 lowest energies |
| `chematic` | `rdkit_embed_multiple_confs(50)` + `rdkit_mmff_optimize` |
| `chematic-v4` | experimental all-in-one ETKDGv4 (`etkdg_v4_aio_embed_seeds`, branch of #1594), 50 seeds + MMFF94 |
| `chematic-quality10` | existing quality profile `etkdg_embed_multiple_confs_mmff_best_gradient(10, diversity_rmsd=1.0)` |
| `chematic-compact10` | new `compact_conformer_ensemble(10, candidates=50)` |

Raw per-molecule results: [`rows.json.gz`](rows.json.gz); full table:
[`summary.md`](summary.md) ([JSON](summary.json)). Produced by
[`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py) and
[`summarize_3d_pdb_recent.py`](../../scripts/benchmarks/summarize_3d_pdb_recent.py)
in the [`pdb-recent-3d`](../../.github/workflows/pdb-recent-3d.yml) workflow
on a GitHub-hosted Linux x86-64 runner (4 vCPU, four molecules at a time).

## Findings

RESULTS_PLACEHOLDER

## Caveats

- One seed, one host. Timings are per molecule with four molecules running
  concurrently on the runner; compare arms within this record only.
- "Within 1 Å of the crystal pose" says a pose was sampled, not that a method
  could pick it without the reference.
- The 1.0 Å threshold and energy ordering were chosen on RDKit's `cdk2.sdf`
  and `bzr.sdf` before this set was scored. This set is now exposed; tune
  further thresholds on new data.
