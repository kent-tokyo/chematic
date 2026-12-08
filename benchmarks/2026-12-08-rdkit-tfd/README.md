# RDKit-compatible torsion fingerprint deviation (2026-12-08)

Pre-registered in [PROTOCOL.md](PROTOCOL.md) (committed before the held-out
runs). chematic built from this branch; RDKit 2026.09.3 from PyPI; Linux
x86-64 cloud host, CPython 3.13.

Molecules whose TFD matrix (5 ETKDGv3 conformers, seed 0xF00D) differs from
`TorsionFingerprints.GetTFDMatrix` in any entry, per setting (default,
`useWeights=False`, `maxDev='spec'`, `ignoreColinearBonds=False`):

| Set | Molecules | Differing |
|---|---:|---:|
| Development: rdkit-js 10k rows 0-1199 (seen) | 1,188 | 0 (after the fixes in PROTOCOL.md) |
| Development: 31 edge molecules (seen) | 31 | 0 (5 refused by both) |
| T1: rdkit-js candidates rows 1000-1999 | 997 (3 not embedded) | 0 |
| T2: recently released PDB ligands v2 | 300 | 0 |

Every value was bit-identical to RDKit's, in all four settings. Time for
the four settings (Python, same host): T1 RDKit 8.87 s, chematic 0.72 s;
T2 RDKit 2.86 s, chematic 0.24 s.

Non-obvious points: RDKit 2026.09's `GetSymmSSSR` returns the relevant
cycles, each normalised (start at the smallest atom, second atom smaller
than the last) and sorted by size and then lexicographically; neighbour
lists follow RDKit's SMILES bond order (ring closures last); and
`CalculateTFD` adds with Python 3.12+'s compensated `sum()`.

Per-run JSON: [t1-rdkit-js-candidates-1000-1999.json](t1-rdkit-js-candidates-1000-1999.json),
[t2-pdb-recent-ligands.json](t2-pdb-recent-ligands.json).

Reproduce:

```
python scripts/benchmarks/bench_rdkit_tfd.py \
  --smi validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi \
  --start 1000 --stop 2000 --out t1.json
python scripts/benchmarks/bench_rdkit_tfd.py \
  --sdf validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf --out t2.json
```
