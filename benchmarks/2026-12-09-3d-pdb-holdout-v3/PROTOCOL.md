# 3D conformers vs RDKit on PDB holdout v3: pre-registered protocol (2026-12-09)

Written and committed **before** the set is fetched or any conformer is
generated. Changing the set, arms, limits or pass rule after seeing results
voids the run; a miss is published as a miss, with the ligand list.

## Question

Does `compact_conformer_ensemble(dielectric="distance")` (MMFF94 with RDKit's
distance-dependent dielectric, ε = 4r, for minimization and ranking; 50
ETKDGv3 candidates, 1.0 Å symmetry-aware pruning, 10 kept) put its **first**
conformer and its **first five** conformers closer to experimental ligand
poses than RDKit 2026.09.3's standard recipes?

The setting was chosen on `pdb-recent-ligands-2026h2-v1` (development) and
checked on `pdb-recent-ligands-2026h2-v2`, both already scored, with RDKit's
own MMFF implementation (`benchmarks/2026-12-09-3d-pose-dielectric`).

## Set

PDB chemical components first released from 2026-06-01 to 2026-12-09
(`--since 2026-06-01 --until 2026-12-09`), **excluding** every component of
[`pdb-recent-ligands-2026h2-v1`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.manifest.json)
and [`pdb-recent-ligands-2026h2-v2`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.manifest.json).
Same filters and fixed sha256 visiting order as
[`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
(X-ray ≤ 2.0 Å, organic elements, 8–80 heavy atoms, instance atoms matching
the CCD graph), first 300 accepted (fewer if the pool runs out; the count is
reported). Crystal heavy-atom coordinates from the deposited entry are the
reference; molecules are embedded from SMILES only.

## Arms (seed 42, 50 candidates, MMFF94 500 iterations, UFF fallback, 300 s per molecule)

| Arm | What it is |
|---|---|
| `rdkit-v3` | RDKit `EmbedMultipleConfs(ETKDGv3)` + `MMFFOptimizeMoleculeConfs` (RDKit default) |
| `rdkit-v3-prune10` | RDKit with `pruneRmsThresh=1.0` while embedding, 10 lowest energies |
| `rdkit-v3-postmin10` | RDKit minimizes all 50, energy order, 1.0 Å symmetry-aware pruning, 10 kept |
| `chematic` | chematic default (`rdkit_embed_multiple_confs` + MMFF94) |
| `chematic-compact10` | `compact_conformer_ensemble()` (constant dielectric) |
| `chematic-compact10-distance` | `compact_conformer_ensemble(dielectric="distance")` |

All arms are those of [`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py)
at the commit that adds this file; four shards on GitHub-hosted Linux x86-64.

## Endpoints

Symmetry-aware heavy-atom RMSD (`rdMolAlign.GetBestRMS`) after optimization,
on the ligands scored in every arm:

* **top-1** and **top-5**: number of ligands with a conformer ≤ 1 Å among the
  first 1 / 5 conformers. For RDKit arms the better of two orders counts: the
  order returned (seed order for `rdkit-v3`) and lowest-energy-first. For
  chematic arms the returned order (already lowest-energy-first).
* Also reported: ≤ 2 Å counts, median best RMSD, top-10, best-of-all, time per
  molecule, failures.

## Pass rule (stated before the run)

1. `chematic-compact10-distance` top-1 and top-5 ≤ 1 Å counts are each **≥**
   the best RDKit arm/order, and **>** on at least one of the two.
2. `chematic` equals `rdkit-v3` (best-of-50 RMSD within 0.01 Å) on at least
   98% of scored ligands (same algorithm and seed).
3. No chematic arm times out on a ligand that `rdkit-v3` finishes.
