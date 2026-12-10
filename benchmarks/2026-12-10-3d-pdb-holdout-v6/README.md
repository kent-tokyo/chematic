# 3D holdout v6: basin reorder keeps top-5/top-10 (PDB 2021H1) — pass

Pre-registered in [PROTOCOL.md](PROTOCOL.md) before the run. Workflow
`pdb-holdout-v6-3d.yml`, run 48542775332; 300 PDB ligands first released
2021-01-01..2021-06-30, all 300 scored in every arm at every seed, seeds
1 / 42 / 2026, 50 candidates per arm, RDKit 2026.09.3. Judge:
`scripts/benchmarks/judge_3d_pdb_holdout_v6.py`.

## Result

Conformers within 1 Å heavy-atom RMSD of the crystal pose, total over three
seeds (top-1 / top-5 / top-10):

| Arm | total |
|---|---:|
| chematic compact10, distance dielectric, **basin reorder** | **290** / 479 / 520 |
| chematic compact10, distance dielectric, energy first | 282 / 479 / 520 |
| RDKit v3 + MMFF distance dielectric, first 10 (same recipe) | 282 / 479 / 520 |
| RDKit v3 + MMFF, first 10 | 257 / 465 / 504 |
| RDKit v3, prune 10 while embedding | 262 / 441 / 493 |
| RDKit v3, 50 conformers | 257 / 409 / 478 |

Per seed, top-1 (basin / energy first / RDKit same recipe): seed 1 96 / 92 / 92,
**seed 42 93 / 95 / 95** (basin behind), seed 2026 101 / 95 / 95. Full table:
[judge.md](judge.md).

Verdict (pre-registered rules): 1. top-5 ≥ energy first and every RDKit arm:
**met** (479 = 479). 2. top-10 likewise: **met** (520 = 520). 3. top-1 ≥ energy
first: **met** (290 vs 282). 4. no chematic timeouts: **met**. **Pass.**

## Reading

- The v5 miss is fixed: the basin pick now only reorders the energy-first
  set, so top-5 and top-10 equal energy first (and here equal RDKit with the
  same recipe), while top-1 gains 8 of 900 (about 1 %).
- The top-1 gain is not uniform: one of three seeds is 2 behind energy first.
- With the same recipe (ETKDGv3, MMFF94 distance dielectric, 1 Å prune)
  chematic energy first and RDKit give identical counts, as in v4 and v5. The
  lead over RDKit's default recipes (+25 to +33 top-1, +14 to +70 top-5) comes
  from the dielectric, which RDKit users can also set.
- `first="basin"` stays opt-in; the default stays energy first.

Development check before registration (consumed v5 set, 2022H1, workflow
`basin-reorder-dev-v5.yml`, run 48537554857): basin 321 / 506 / 558, energy
first 312 / 504 / 558, RDKit same recipe 312 / 505 / 558.

PDB 2021H1 is now used; a later 3D holdout needs a new release window.
