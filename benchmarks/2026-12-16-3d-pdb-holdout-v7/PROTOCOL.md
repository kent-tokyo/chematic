# 3D conformers and force field vs RDKit on unseen PDB ligands, three platforms (PDB holdout v7): pre-registered protocol (2026-12-16)

Written and committed **before** the set is fetched or any conformer is
generated. Changing the set, arms, seeds, limits or pass rule after seeing
results voids the run; a miss is published as a miss.

## Question

On ligands no chematic 3D work has seen, does chematic (1) reproduce RDKit
2026.9.3 exactly when asked for RDKit's own procedure, on every platform it is
judged on, and (2) return conformer ensembles that recover the crystal pose
at least as often as every RDKit recipe, and more often at top-1 than RDKit's
default recipes?

Method fixed at the commit that adds this file. Nothing was tuned on the set
below. Development numbers for the same arms come from holdouts v3–v6
(PDB 2026H2, 2021H2, 2022H1, 2021H1).

## Set

PDB chemical components first released **2016-01-01 to 2016-06-30**, a window
no earlier chematic holdout used (3D: 2021H1 v6, 2021H2 v4, 2022H1 v5,
2026H2 v1–v3; isomer truth 2018 pilot, 2019–2020 reserved, 2017 next;
stereo 2026-01..05; drawing 2025; standardization / fingerprints 2023H2,
2024H1, 2024H2; Avalon 2022H2, 2023H1). Same filters and fixed sha256
visiting order as
[`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
(X-ray ≤ 2.0 Å, organic elements, 8–80 heavy atoms, instance atoms matching
the CCD graph), first 300 accepted. Crystal heavy-atom coordinates are the
reference; molecules are embedded from SMILES only. A release date does not
prove that scaffolds are independent of development data.

## Part A: same-seed parity with the local RDKit wheel

[`rdkit_3d_platform_parity.py --sdf`](../../scripts/validation/rdkit_3d_platform_parity.py)
on every single-fragment record RDKit embeds, with a chematic wheel built from
the commit under test and RDKit 2026.9.3 from PyPI on the same runner
(GitHub-hosted `ubuntu-latest`, `windows-latest`, `macos-latest`). Lanes:
ETKDGv3 seed 42 coordinates within 0.01 Å without alignment; MMFF94 energy at
RDKit's coordinates (relative 1e-6); `MMFFOptimizeMolecule(maxIters=200)`
status, energy (relative 1e-4) and coordinates (1e-3 Å). Bounds matrices are
recorded bit for bit, not judged.

Judged on Linux x86-64 and Windows x86-64. **macOS arm64 is recorded, not
judged**: on the RDKit.js 10k sample it currently matches 206/492 ETKDG
results (floating-point contraction differences), a known gap that later work
addresses; this run records its state on unseen molecules.

## Part B: pose recovery (Linux x86-64, seeds 42, 1, 2026)

50 candidates, MMFF94 500 iterations, UFF fallback, 300 s per molecule, arms as
in [`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py),
four shards per seed:

| Arm | What it is |
|---|---|
| `rdkit-v3` | RDKit `EmbedMultipleConfs(ETKDGv3)` + `MMFFOptimizeMoleculeConfs` (RDKit default) |
| `rdkit-v3-prune10` | RDKit `pruneRmsThresh=1.0` while embedding, 10 lowest energies |
| `rdkit-v3-postmin10` | RDKit minimizes all 50, energy order, 1.0 Å symmetry-aware pruning, 10 kept |
| `rdkit-v3-postmin10-distance` | the same with MMFF94 distance-dependent dielectric (ε = 4r): RDKit configured like chematic |
| `chematic` | `rdkit_embed_multiple_confs` (RDKit-compatible ETKDGv3), reported only |
| `chematic-compact10-distance` | `compact_conformer_ensemble(dielectric="distance")` (**candidate**) |

Endpoint: symmetry-aware heavy-atom RMSD (`rdMolAlign.GetBestRMS`) after
optimization, on ligands scored in every arm, per seed; **top-k** = ligands
with a conformer ≤ 1 Å among the first k (k = 1, 5, 10). chematic arms:
returned order. RDKit arms: returned order and lowest-energy-first counted
separately, the better count used. Computed by
[`judge_3d_pdb_holdout_v7.py`](../../scripts/benchmarks/judge_3d_pdb_holdout_v7.py).

## Pass rule (stated before the run)

1. **Parity:** on Linux and on Windows, every compared molecule matches in the
   ETKDG, MMFF energy and MMFF optimize lanes.
2. **top-5** (three-seed total): candidate ≥ every RDKit arm.
3. **top-10** (three-seed total): candidate ≥ every RDKit arm.
4. **top-1** (three-seed total): candidate > `rdkit-v3`, `rdkit-v3-prune10`
   and `rdkit-v3-postmin10`.
5. **top-1** (three-seed total): candidate ≥ `rdkit-v3-postmin10-distance`.
6. No chematic arm times out on a ligand that `rdkit-v3` finishes.

Reported, not judged: macOS parity; candidate strictly above the same-recipe
RDKit arm; per-seed counts (a seed where another arm is ahead is named in the
README).

Wording if it passes: "matches RDKit exactly on Linux and Windows, and its
compact ensemble recovers crystal poses more often at top-1 than RDKit's
default recipes on this set"; the lead over RDKit configured with the same
dielectric is claimed only if rule 5 holds strictly.
