# 3D basin reorder keeps top-5/top-10, three seeds (PDB holdout v6): pre-registered protocol (2026-12-10)

Written and committed **before** the set is fetched or any conformer is
generated. Changing the set, arms, seeds, limits or pass rule after seeing
results voids the run; a miss is published as a miss.

## Question

Holdout v5 ([`../2026-12-09-3d-pdb-holdout-v5`](../2026-12-09-3d-pdb-holdout-v5/README.md))
found that `first="basin"` gained at top-1 (315 vs 312) but lost at top-5 and
top-10 (492 / 546 vs energy-first 504 / 558 and RDKit same recipe 505 / 558):
the basin pick was inserted before pruning and pushed good conformers out.
The basin pick now only **reorders the energy-first pruned set**: the
conformer standing for the largest Boltzmann-weighted neighbourhood
(kT 1 kcal/mol, 1 Å; the pick itself, or the kept conformer that pruned it)
moves to the front, the rest keep energy order. Top-10 equals energy-first by
construction. Does it keep top-5 and top-10 at least at energy-first and
every RDKit recipe, without losing top-1?

Method fixed at the commit that adds this file (PR #1875). Development check
on the consumed v5 set (workflow `basin-reorder-dev-v5.yml`, run
48537554857, chematic arms re-run, RDKit arms as recorded in v5), totals over
seeds 1 / 42 / 2026 (top-1 / top-5 / top-10): basin 321 / 506 / 558,
energy-first 312 / 504 / 558, RDKit `postmin10-distance` 312 / 505 / 558.
Nothing was tuned on the set below; kT and radius are unchanged from v5.

## Set

PDB chemical components first released **2021-01-01 to 2021-06-30**, a window
no earlier chematic holdout used (3D: 2021H2 v4, 2022H1 v5, 2026H2 v1-v3;
stereo 2026-01..05; drawing 2025; standardization / fingerprints 2023H2,
2024H1, 2024H2; Avalon 2022H2, 2023H1). Same filters and fixed sha256
visiting order as
[`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
(X-ray ≤ 2.0 Å, organic elements, 8–80 heavy atoms, instance atoms matching
the CCD graph), first 300 accepted. Crystal heavy-atom coordinates are the
reference; molecules are embedded from SMILES only.

## Arms (50 candidates, MMFF94 500 iterations, UFF fallback, 300 s per molecule)

Seeds **42, 1 and 2026**, every arm at every seed, as in v5:

| Arm | What it is |
|---|---|
| `rdkit-v3` | RDKit `EmbedMultipleConfs(ETKDGv3)` + `MMFFOptimizeMoleculeConfs` (RDKit default) |
| `rdkit-v3-prune10` | RDKit `pruneRmsThresh=1.0` while embedding, 10 lowest energies |
| `rdkit-v3-postmin10` | RDKit minimizes all 50, energy order, 1.0 Å symmetry-aware pruning, 10 kept |
| `rdkit-v3-postmin10-distance` | the same with MMFF94 distance-dependent dielectric (ε = 4r) |
| `chematic-compact10-distance` | `compact_conformer_ensemble(dielectric="distance")` (energy first) |
| `chematic-compact10-distance-basin` | the same with `first="basin"` (**candidate**) |

Arms as in [`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py);
four shards per seed on GitHub-hosted Linux x86-64; RDKit 2026.9.3 from PyPI;
chematic wheel built from the commit under test. Workflow
`pdb-holdout-v6-3d.yml`.

## Endpoints

Symmetry-aware heavy-atom RMSD (`rdMolAlign.GetBestRMS`) after optimization,
on ligands scored in every arm, per seed: **top-k** = ligands with a
conformer ≤ 1 Å among the first k (k = 1, 5, 10). chematic arms: returned
order. RDKit arms: returned order and lowest-energy-first counted separately,
the better count used. Computed by
[`judge_3d_pdb_holdout_v6.py`](../../scripts/benchmarks/judge_3d_pdb_holdout_v6.py).

## Pass rule (stated before the run), totals over the three seeds

1. **top-5:** candidate ≥ `chematic-compact10-distance` and ≥ every RDKit arm.
2. **top-10:** candidate ≥ `chematic-compact10-distance` and ≥ every RDKit arm.
3. **top-1:** candidate ≥ `chematic-compact10-distance`.
4. No chematic arm times out on a ligand that `rdkit-v3` finishes.

Reported, not judged: candidate top-1 strictly above every RDKit arm and
above energy-first; per-seed counts (a seed where another arm is ahead is
named in the README).

Whatever the outcome, `first="basin"` stays opt-in and the default stays
energy first; a pass is reported as "not worse at top-5/top-10", not as a
3D lead over RDKit.
