# 3D unseen-set comparison: pre-registered protocol (2026-12-07)

Written and committed **before** the set is fetched or any conformer is
generated, so that the choices below cannot depend on the results.

## Set

PDB chemical components first released from 2026-06-01 to 2026-12-07
(`--since 2026-06-01 --until 2026-12-07`), **excluding** every component in
[`pdb-recent-ligands-2026h2-v1`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.manifest.json),
whose 300 ligands chematic's 3D work has already scored and tuned against.
Same selection, filters and fixed sha256 visiting order as
[`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
(X-ray ≤ 2.0 Å, organic elements, 8–80 heavy atoms, instance atoms matching
the CCD graph), first 300 accepted. The set is then screened against earlier
development sets with the exposure-screen script; a graph match is reported,
not removed silently.

## Arms and limits (identical for every arm)

RDKit 2026.9.3 ETKDGv3 and chematic from the same commit, seed 42, 50
conformers requested, MMFF optimisation, one process per molecule with a
**300 s wall-clock limit**. chematic arms: `chematic` (default),
`chematic-compact10`, `chematic-quality10`. RDKit arms: `rdkit-v3`,
`rdkit-v3-prune10`. The arms and the limit are those of
[`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py);
changing them after seeing results voids the run.

## Reported

Per arm: ligands reaching ≤ 1 Å and ≤ 2 Å heavy-atom RMSD (symmetry-aware
best RMS) at best-of-1/5/10/50 MMFF; timeout and error counts; conformers
returned; median and p90 seconds. Paired counts against `rdkit-v3`.

## Stated expectations (to be checked, not tuned to)

1. Default `chematic` equals `rdkit-v3` within noise (the same algorithm and seed).
2. `chematic-compact10` returns fewer conformers and reaches ≤ 1 Å at
   best-of-10 on at least as many ligands as `rdkit-v3-prune10`.
3. No chematic arm times out on a ligand that `rdkit-v3` finishes.

Any miss is published as a miss, with the ligand list.
