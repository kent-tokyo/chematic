# 3D conformers vs RDKit with the same dielectric, three seeds: pre-registered protocol (2026-12-09)

Written and committed **before** the set is fetched or any conformer is
generated. Changing the set, arms, seeds, limits or pass rule after seeing
results voids the run; a miss is published as a miss, with the ligand list.

## Questions

The v3 holdout ([`../2026-12-09-3d-pdb-holdout-v3`](../2026-12-09-3d-pdb-holdout-v3/README.md))
compared `compact_conformer_ensemble(dielectric="distance")` with RDKit
recipes that use MMFF94's default constant dielectric, on one seed. The
external 1.3.4-candidate review asked for:

1. **Same recipe.** RDKit given the same distance-dependent dielectric
   (`SetMMFFDielectricModel(2)`, constant 4), the same 50 candidates, the
   same 500-iteration minimization budget and the same selection (energy
   order, 1.0 Å symmetry-aware pruning, 10 kept). Expected: chematic and
   RDKit give the same conformers (parity, not superiority).
2. **Another set and several seeds.** Does the distance-dielectric recipe's
   top-1 / top-5 advantage over RDKit's constant-dielectric recipes repeat on
   a different PDB set with three seeds?

## Set

PDB chemical components first released from **2021-07-01 to 2021-12-31**, a
window no earlier chematic holdout used (3D v1-v3: 2026-06..12; stereo v3
2026-01..05; drawing 2025; standardization 2023H2 / 2024H1; Avalon 2022H2,
2023H1 reserved). Same filters and fixed sha256 visiting order as
[`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
(X-ray ≤ 2.0 Å, organic elements, 8–80 heavy atoms, instance atoms matching
the CCD graph), first 300 accepted (fewer if the pool runs out; the count is
reported). Crystal heavy-atom coordinates are the reference; molecules are
embedded from SMILES only. Ligands released in 2021 may resemble molecules
seen during earlier development; release date is the only separation.

## Arms (50 candidates, MMFF94 500 iterations, UFF fallback, 300 s per molecule)

Seeds **42, 1 and 2026**, every arm at every seed:

| Arm | What it is |
|---|---|
| `rdkit-v3` | RDKit `EmbedMultipleConfs(ETKDGv3)` + `MMFFOptimizeMoleculeConfs` (RDKit default) |
| `rdkit-v3-prune10` | RDKit with `pruneRmsThresh=1.0` while embedding, 10 lowest energies |
| `rdkit-v3-postmin10` | RDKit minimizes all 50, energy order, 1.0 Å symmetry-aware pruning, 10 kept |
| `rdkit-v3-postmin10-distance` | the same with RDKit's MMFF94 set to the distance-dependent dielectric (ε = 4r) |
| `chematic-compact10` | `compact_conformer_ensemble()` (constant dielectric) |
| `chematic-compact10-distance` | `compact_conformer_ensemble(dielectric="distance")` |

Arms as in [`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py)
at the commit that adds this file; four shards per seed on GitHub-hosted
Linux x86-64; RDKit 2026.9.3 from PyPI; chematic wheel built from that commit.

## Endpoints

Symmetry-aware heavy-atom RMSD (`rdMolAlign.GetBestRMS`) after optimization,
on the ligands scored in every arm, per seed: **top-k** = ligands with a
conformer ≤ 1 Å among the first k (k = 1, 5, 10). RDKit arms: better of the
returned order and lowest-energy-first; chematic arms: returned order.
Computed by [`judge_3d_pdb_holdout_v4.py`](../../scripts/benchmarks/judge_3d_pdb_holdout_v4.py).

## Pass rule (stated before the run)

1. **Same-recipe parity:** at every seed, `chematic-compact10-distance` and
   `rdkit-v3-postmin10-distance` agree (first conformer and best conformer
   RMSD both within 0.01 Å, same ensemble size) on ≥ 98% of scored ligands.
2. **Recipe advantage repeats:** at every seed, `chematic-compact10-distance`
   top-1 and top-5 are each ≥ the best of `rdkit-v3`, `rdkit-v3-prune10` and
   `rdkit-v3-postmin10`; summed over the three seeds, strictly greater on
   top-1 or top-5.
3. No chematic arm times out on a ligand that `rdkit-v3` finishes.

Whatever the outcome, the comparison with `rdkit-v3-postmin10-distance` is
reported as parity: RDKit reaches the same numbers with the same settings,
and the claim of rule 2 is about the recipes as offered by default.
