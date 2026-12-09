# 3D top-1 conformer vs RDKit, three seeds (PDB holdout v5): pre-registered protocol (2026-12-09)

Written and committed **before** the set is fetched or any conformer is
generated. Changing the set, arms, seeds, limits or pass rule after seeing
results voids the run; a miss is published as a miss.

## Question

Holdout v4 ([`../2026-12-09-3d-pdb-holdout-v4`](../2026-12-09-3d-pdb-holdout-v4/README.md))
showed that the distance-dielectric compact ensemble leads at top-5 but not at
top-1. `compact_conformer_ensemble(dielectric="distance", first="basin")`
puts first the candidate with the largest Boltzmann-weighted neighbourhood
(Σ exp(-(E_j - E_min)/kT) over candidates within 1 Å symmetry-aware
heavy-atom RMSD, kT = 1 kcal/mol) instead of the lowest-energy one; the rest
stay in energy order. Does its **first conformer** reach the crystal pose
(≤ 1 Å) on more ligands than every RDKit recipe, without losing top-5?

The setting was chosen on the already-scored sets 2026H2 v1-v3 and 2021H2 v4
([development record](../2026-12-09-3d-top1-basin/README.md)); no parameter
was tuned on the set below.

## Set

PDB chemical components first released **2022-01-01 to 2022-06-30**, a window
no earlier chematic holdout used (3D: 2021H2, 2026H2; stereo 2026-01..05;
drawing 2025; standardization 2023H2 / 2024H1 / 2024H2; Avalon 2022H2,
2023H1). Same filters and fixed sha256 visiting order as
[`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
(X-ray ≤ 2.0 Å, organic elements, 8–80 heavy atoms, instance atoms matching
the CCD graph), first 300 accepted. Crystal heavy-atom coordinates are the
reference; molecules are embedded from SMILES only.

## Arms (50 candidates, MMFF94 500 iterations, UFF fallback, 300 s per molecule)

Seeds **42, 1 and 2026**, every arm at every seed:

| Arm | What it is |
|---|---|
| `rdkit-v3` | RDKit `EmbedMultipleConfs(ETKDGv3)` + `MMFFOptimizeMoleculeConfs` (RDKit default) |
| `rdkit-v3-prune10` | RDKit `pruneRmsThresh=1.0` while embedding, 10 lowest energies |
| `rdkit-v3-postmin10` | RDKit minimizes all 50, energy order, 1.0 Å symmetry-aware pruning, 10 kept |
| `rdkit-v3-postmin10-distance` | the same with MMFF94 distance-dependent dielectric (ε = 4r) |
| `chematic-compact10-distance` | `compact_conformer_ensemble(dielectric="distance")` |
| `chematic-compact10-distance-basin` | the same with `first="basin"` (**candidate**) |

Arms as in [`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py)
at the commit that adds this file; four shards per seed on GitHub-hosted
Linux x86-64; RDKit 2026.9.3 from PyPI; chematic wheel built from that commit.

## Endpoints

Symmetry-aware heavy-atom RMSD (`rdMolAlign.GetBestRMS`) after optimization,
on ligands scored in every arm, per seed: **top-k** = ligands with a
conformer ≤ 1 Å among the first k (k = 1, 5, 10). Each arm is counted in one
order at a time — one guess per ligand at top-1. chematic arms: returned
order. RDKit arms: returned order and lowest-energy-first are counted
separately and the better count is used. The v4 per-ligand "better of either
order" count (two guesses for `rdkit-v3`) is reported but not judged.
Computed by [`judge_3d_pdb_holdout_v5.py`](../../scripts/benchmarks/judge_3d_pdb_holdout_v5.py).

## Pass rule (stated before the run)

1. **top-1:** summed over the three seeds, the candidate's top-1 is strictly
   greater than every RDKit arm's summed top-1. Per-seed counts are reported;
   a seed where an RDKit arm is ahead is named in the README.
2. **top-5:** summed over the three seeds, the candidate's top-5 is ≥ every
   RDKit arm's summed top-5.
3. No chematic arm times out on a ligand that `rdkit-v3` finishes.

Development expectation (not part of the rule): on v4 the candidate led
`rdkit-v3-prune10` at two of three seeds (93 vs 84, 88 vs 83) and trailed at
one (82 vs 87).
