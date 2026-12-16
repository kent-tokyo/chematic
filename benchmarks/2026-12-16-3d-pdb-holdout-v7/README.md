# 3D holdout v7: RDKit parity on three platforms and pose recovery (PDB 2016H1): pass

Pre-registered in [PROTOCOL.md](PROTOCOL.md) before the set was fetched.
Workflow `pdb-holdout-v7-3d.yml`, run 49712059665; 300 PDB ligands first
released 2016-01-01..2016-06-30, 299 scored in every arm at every seed (one
ligand RDKit cannot embed), seeds 1 / 42 / 2026, 50 candidates per arm,
RDKit 2026.09.3. Judge: `scripts/benchmarks/judge_3d_pdb_holdout_v7.py`.

## Part A: same-seed parity with the local RDKit wheel

Matched / compared (ETKDG within 0.01 Å, MMFF energy within 1e-6 relative,
MMFF optimize status + energy 1e-4 relative + coordinates 1e-3 Å; bounds bit
for bit, recorded only):

| Platform | bounds | ETKDG | MMFF energy | MMFF optimize |
|---|---:|---:|---:|---:|
| Linux x86-64 (judged) | 299 / 299 | 299 / 299 | 299 / 299 | 297 / 297 |
| Windows x86-64 (judged) | 299 / 299 | 299 / 299 | 299 / 299 | 297 / 297 |
| macOS arm64 (recorded) | 0 / 299 | 94 / 299 | 299 / 299 | 288 / 297 |

Linux and Windows reproduce RDKit exactly on every unseen molecule (maximum
difference 0). macOS arm64 does not: RDKit's arm64 wheel is compiled with
floating-point contraction (fused multiply-add), which chematic did not
follow when this run was made. Bounds differ by at most 7e-15; ETKDG
coordinates then diverge.

## Part B: pose recovery (Linux x86-64)

Ligands with a conformer within 1 Å heavy-atom RMSD of the crystal pose,
total over three seeds (top-1 / top-5 / top-10):

| Arm | total |
|---|---:|
| chematic compact10, distance dielectric (**candidate**) | **353** / **573** / **612** |
| RDKit v3 + MMFF distance dielectric, first 10 (same recipe) | 353 / 573 / 612 |
| RDKit v3 + MMFF, first 10 | 345 / 554 / 608 |
| RDKit v3, prune 10 while embedding | 342 / 528 / 582 |
| RDKit v3, 50 conformers (RDKit default) | 346 / 483 / 547 |
| chematic `rdkit_embed_multiple_confs` (reported) | 324 / 483 / 546 |

RDKit arms are credited with the better of returned order and energy order;
chematic arms get one order. Per seed: [judge.md](judge.md).

Verdict (pre-registered rules): 1. parity on Linux and Windows in every lane:
**met**. 2. top-5 ≥ every RDKit arm: **met** (573). 3. top-10 ≥ every RDKit
arm: **met** (612). 4. top-1 above every RDKit default recipe: **met** (353 vs
at most 346). 5. top-1 ≥ RDKit with the same recipe: **met** (353 = 353).
6. no chematic timeouts: **met**. **Pass.**

## Reading

- On unseen ligands, chematic reproduces RDKit's ETKDG and MMFF94 on Linux and
  Windows exactly.
- The pose-recovery lead over RDKit's default recipes (+7 to +11 top-1 of 897,
  +19 to +90 top-5) comes from the recipe (minimize all, energy order,
  distance dielectric). RDKit configured the same way gives identical counts,
  so this is parity of method, not a better algorithm.
- macOS arm64 is the open gap: the evaluator runs there.

PDB 2016H1 is now used; a later 3D holdout needs a new release window.
