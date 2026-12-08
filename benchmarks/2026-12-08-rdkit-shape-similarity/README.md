# RDKit-compatible grid shape scores (2026-12-08)

Pre-registered in [PROTOCOL.md](PROTOCOL.md) (commit c6ba23a1, before the
held-out runs). chematic built from this branch; RDKit 2026.09.3 from PyPI;
Linux x86-64 cloud host, CPython 3.13.

Pairs with any differing score, out of all pairs (7 settings each:
Tanimoto, Protrude, Protrude without reordering, Tversky 0.3/0.7, Tanimoto
with H, Tanimoto on a 0.4 Å 4-bit 2-layer grid, self-Tanimoto):

| Set | Pairs | Differing |
|---|---:|---:|
| Development: rdkit-js 10k rows 0-299 (seen) | 297 | 0 (2 before the axis-sign fix) |
| S1: recently released PDB ligands v2, centred | 300 | 0 |
| S2: rdkit-js candidates rows 0-999, AddHs + ETKDG | 993 | 0 |

Every score was bit-identical to RDKit's. Time for all seven settings
(Python, both libraries, same host): S1 RDKit 0.78 s, chematic 0.54 s;
S2 RDKit 3.49 s, chematic 2.40 s.

The one non-obvious step: RDKit puts both shapes in the principal-axis
frame of the first molecule, and the axis signs come from Eigen's iterative
`SelfAdjointEigenSolver`. RDKit's PyPI wheels behave like Eigen 3.3's
deflation test; with Eigen 3.4's test, 2 of the 297 development pairs got a
flipped axis and a slightly different grid.

Per-run JSON: [s1-pdb-recent-ligands.json](s1-pdb-recent-ligands.json),
[s2-rdkit-js-candidates-0-999.json](s2-rdkit-js-candidates-0-999.json).

Reproduce:

```
python scripts/benchmarks/bench_rdkit_shape_similarity.py \
  --sdf validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf --center --out s1.json
python scripts/benchmarks/bench_rdkit_shape_similarity.py \
  --smi validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi \
  --start 0 --stop 1000 --out s2.json
```
