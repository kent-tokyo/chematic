# 3D conformers vs RDKit on PDB holdout v3 (2026-12-09): pass

Run of the [pre-registered protocol](PROTOCOL.md): workflow run
[48184256732](https://github.com/kent-tokyo/chematic/actions/runs/48184256732),
GitHub-hosted Linux x86-64, chematic built from main `0dbdce63` (#1827), RDKit
2026.9.3. Set: [`pdb-recent-ligands-2026h2-v3`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v3.manifest.json),
300 components released 2026-06-01..2026-12-09, disjoint from v1 and v2
(1,168 candidates; 618 without a usable entry, 42 prefilter, 29 atom-count,
3 template). All 300 scored in every arm. Per-ligand rows: [`rows.json.gz`](rows.json.gz);
full tables: [`summary.md`](summary.md).

## Pass rule

Ligands with a conformer ≤ 1 Å from the crystal pose among the first k
optimized conformers (RDKit arms: better of returned order and lowest-energy order):

| Arm | top-1 | top-5 | top-10 | median top-1 RMSD |
|---|---:|---:|---:|---:|
| `rdkit-v3` (RDKit default; seed / energy order) | 79 / 78 | 158 / 138 | 195 / 162 | 1.50 Å |
| `rdkit-v3-prune10` | 84 | 166 | 192 | 1.46 Å |
| `rdkit-v3-postmin10` | 77 | 190 | 210 | 1.46 Å |
| `chematic-compact10` | 77 | 190 | 210 | 1.46 Å |
| **`chematic-compact10-distance`** | **86** | **193** | **216** | **1.42 Å** |

1. top-1 86 ≥ 84 and top-5 193 ≥ 190, strictly greater on both: **met**.
2. Default `chematic` equals `rdkit-v3` (best-of-50 within 0.01 Å) on
   299/300 ligands (99.7% ≥ 98%): **met**.
3. No timeouts or errors in any arm: **met**.

Per ligand (best RMSD over the returned ensemble, difference > 0.1 Å),
`chematic-compact10-distance` is closer than `rdkit-v3-prune10` on 130
ligands and farther on 67; against `rdkit-v3-postmin10` 108 vs 55.

The margins at top-1 (+2 over RDKit's best recipe, +7 over its default) are
small relative to one set of 300 ligands; the distance-dielectric ensemble is
best at every k reported, and the result repeats the direction seen on the
development sets (`../2026-12-09-3d-pose-dielectric`). RDKit could reach the
same numbers by setting the same MMFF dielectric by hand; the claim is about
the recipes as offered. Cost: 1.17 s median per molecule (embedding and
minimization included) vs 1.61 s for RDKit default embed + MMFF on the same runner.
