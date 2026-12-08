# RDKit-compatible shape alignment (2026-12-08)

Pre-registered in [PROTOCOL.md](PROTOCOL.md) (committed before the held-out
runs). chematic built from this branch; RDKit 2026.09.3 from PyPI; Linux
x86-64 cloud host, CPython 3.13.

Pairs (molecule i aligned onto molecule i+1, one ETKDGv3 conformer, seed
0xF00D) whose result differs from `rdShapeAlign.AlignMol` (shape Tanimoto,
colour Tanimoto, every aligned coordinate) or `rdShapeAlign.ScoreMol`, per
setting (alignment: colours on/off at `opt_param` 1.0, colours on at 0.5 and
0.0; scores: colours on/off):

| Set | Pairs | Differing |
|---|---:|---:|
| Development: rdkit-js 10k rows 0-299 (seen) | 297 | 0 (after the fixes in PROTOCOL.md) |
| A1: rdkit-js candidates rows 2000-2999 | 997 (3 not embedded) | 0 |
| A2: recently released PDB ligands v2 | 300 | 0 |

Every score and coordinate was bit-identical to RDKit's, in all six
settings. Time for the four alignment settings (Python, same host): A1 RDKit
9.81 s, chematic 9.34 s; A2 RDKit 2.24 s, chematic 2.26 s (same algorithm,
single-threaded, so about equal).

Non-obvious points: PubChem's optimiser keeps coordinates as `float` and uses
an approximate `exp`; RDKit wheels build Eigen 3.3, whose eigen solver
(used for the canonical frame) has its own `hypot` and shift; and the colour
features are RDKit's Gobbi-Poppinger SMARTS, matched in RDKit's atom order.

Per-run JSON: [a1-rdkit-js-candidates-2000-2999.json](a1-rdkit-js-candidates-2000-2999.json),
[a2-pdb-recent-ligands.json](a2-pdb-recent-ligands.json).

Reproduce:

```
python scripts/benchmarks/bench_rdkit_shape_align.py \
  --smi validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi \
  --start 2000 --stop 3000 --out a1.json
python scripts/benchmarks/bench_rdkit_shape_align.py \
  --sdf validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf --out a2.json
```
