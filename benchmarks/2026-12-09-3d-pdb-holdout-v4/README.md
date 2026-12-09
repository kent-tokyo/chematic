# 3D conformers vs RDKit with the same dielectric, three seeds (2026-12-09): partial miss

Run of the [pre-registered protocol](PROTOCOL.md): workflow run
[48233624671](https://github.com/kent-tokyo/chematic/actions/runs/48233624671),
GitHub-hosted Linux x86-64, chematic built from the protocol commit, RDKit
2026.9.3. Set: [`pdb-ligands-2021h2-v4`](../../validation/benchmark_corpora/pdb-ligands-2021h2-v4.manifest.json),
300 PDB components released 2021-07..12. All 300 scored in every arm at every
seed. Judge output: [`judge.md`](judge.md) / [`judge.json`](judge.json);
per-seed tables `summary-seed*.md`; per-ligand rows [`rows.json.gz`](rows.json.gz).

## Verdict

| Rule | Result |
|---|---|
| 1. Same recipe: chematic `compact10-distance` = RDKit `postmin10-distance` on ≥ 98% | **met: 300/300 at each seed** (and constant-dielectric `compact10` = `postmin10` on every count) |
| 2. Distance recipe ≥ every RDKit constant-dielectric recipe at top-1 and top-5, each seed | **not met** (top-5 met at every seed; top-1 not) |
| 3. No chematic timeouts | met |

Ligands with a conformer ≤ 1 Å among the first k (judge rule: for RDKit arms
the better of returned and lowest-energy order, per ligand):

| Arm | seed 1 | seed 42 | seed 2026 | total top-1 / 5 / 10 |
|---|---:|---:|---:|---:|
| `rdkit-v3` | 93 / 156 / 173 | 99 / 147 / 163 | 97 / 153 / 171 | 289 / 456 / 507 |
| `rdkit-v3-prune10` | 84 / 146 / 168 | 83 / 145 / 164 | 87 / 143 / 161 | 254 / 434 / 493 |
| `rdkit-v3-postmin10` | 77 / 149 / 161 | 79 / 150 / 169 | 84 / 149 / 170 | 240 / 448 / 500 |
| `rdkit-v3-postmin10-distance` | 85 / 161 / 172 | 80 / 160 / 175 | 79 / 155 / 171 | 244 / 476 / 518 |
| `chematic-compact10` | 77 / 149 / 161 | 79 / 150 / 169 | 84 / 149 / 170 | 240 / 448 / 500 |
| **`chematic-compact10-distance`** | 85 / 161 / 172 | 80 / 160 / 175 | 79 / 155 / 171 | 244 / 476 / 518 |

## Reading

- **Parity is exact.** With the same dielectric, candidates, budget and
  selection, chematic and RDKit return the same ensembles on all 900
  ligand-seed pairs. Any gain of the distance recipe is available to RDKit
  users who set it by hand.
- **Top-5 advantage repeats; top-1 does not.** The distance recipe has the
  most ligands within 1 Å among the first five at every seed (476 vs 456 for
  the best constant-dielectric RDKit recipe, summed). At top-1 it is behind.
  The judge credits `rdkit-v3` with the better of two single picks per ligand
  (its first seed-order conformer or its lowest-energy one), which is close to
  two guesses: counted one order at a time, `rdkit-v3` top-1 is 68 / 71 / 71
  (returned) and 76 / 79 / 84 (energy). Even then `rdkit-v3-prune10` (84 / 83
  / 87) is level with or ahead of the distance recipe (85 / 80 / 79), so the
  v3 top-1 result (86 vs 84) did not repeat on this set.
- Median time per molecule (embedding + minimization + selection): distance
  recipe 2.2-2.6 s, `rdkit-v3` 2.9-3.3 s, `rdkit-v3-prune10` 1.5-1.9 s.

No change to defaults follows from this run.
