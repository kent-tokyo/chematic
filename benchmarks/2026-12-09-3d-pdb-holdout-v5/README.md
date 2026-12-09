# 3D holdout v5: basin first pick vs RDKit (PDB 2022H1) — partial miss

Pre-registered in [PROTOCOL.md](PROTOCOL.md) before the run. Workflow
`pdb-holdout-v5-3d.yml`, run 48324667361; 300 PDB ligands first released
2022-01-01..2022-06-30, 299 scored in every arm (one MMFF-untyped), seeds
1 / 42 / 2026, 50 candidates per arm, RDKit 2026.09.3. Judge:
`scripts/benchmarks/judge_3d_pdb_holdout_v5.py` (one guess per ligand; for
RDKit arms the better of the two single orders is taken).

## Result

Conformers within 1 Å heavy-atom RMSD of the crystal pose, total over three
seeds (top-1 / top-5 / top-10):

| Arm | total |
|---|---:|
| chematic compact10, distance dielectric, **basin first** | **315** / 492 / 546 |
| chematic compact10, distance dielectric, energy first | 312 / 504 / 558 |
| RDKit v3 + MMFF distance dielectric, first 10 (same recipe) | 312 / **505** / 558 |
| RDKit v3 + MMFF, first 10 | 278 / 465 / 529 |
| RDKit v3, prune 10 while embedding | 275 / 451 / 508 |
| RDKit v3, 50 conformers | 278 / 421 / 495 |

Per seed (basin vs best RDKit arm, top-1): seed 1 103 vs 103, seed 42 107 vs
104, seed 2026 105 vs 105.

Verdict (pre-registered rules):

1. Basin top-1 total above every RDKit arm: **met** (315 vs 312).
2. Basin top-5 total at least every RDKit arm: **NOT met** (492 vs 505).
3. No chematic timeouts: met.

So v5 is a **partial miss**. The top-1 gain from the basin pick is +3 of 897
(1 %), ties RDKit in two of three seeds, and costs 12-13 at top-5 and top-10.

## Reading

- With the same recipe (ETKDGv3, MMFF94 with distance-dependent dielectric,
  energy order, 1 Å prune), chematic and RDKit give the same counts
  (312/504-505/558): parity, as in v4.
- Against RDKit's default recipes (constant dielectric) chematic leads by
  34-37 at top-1 and 27-53 at top-5 on every seed. That lead comes from the
  dielectric setting, which RDKit users can also choose.
- The basin pick does not separate chematic from an RDKit user who applies
  the same recipe. It stays opt-in (`first="basin"`); the default stays
  energy first.
- The v4-style per-ligand either-order count for `rdkit-v3` is 338 top-1,
  but that is two guesses per ligand and is not a fair top-1 comparison.

PDB 2022H1 is now used; a later 3D holdout needs a new release window.
