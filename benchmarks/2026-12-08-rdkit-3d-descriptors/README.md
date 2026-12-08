# RDKit-compatible 3D descriptor vectors (2026-12-08)

Pre-registered in [PROTOCOL.md](PROTOCOL.md) (committed in 3a8854fe before
the held-out sets were run). chematic built from this branch; RDKit
2026.09.3 from PyPI; Linux x86-64 cloud host, CPython 3.13.

| Set | Molecules | AUTOCORR3D | RDF | MORSE | WHIM | GETAWAY | CoulombMat |
|---|---:|---:|---:|---:|---:|---:|---:|
| Development: rdkit-js 10k rows 0-299 (seen) | 297 | 0 | 0 | 0 | 0 | 0 | 0 |
| H1: recently released PDB ligands v2, heavy atoms only | 300 | 0 | 0 | 0 | 0 | 0 | 0 |
| H2: rdkit-js candidates rows 0-999, AddHs + ETKDG seed 0xF00D | 993 | 0 | 0 | 0 | 0 | 0 | 0 |

Cells are molecules with at least one differing value. Every value
(1,123 per molecule plus the Coulomb matrix) was identical; RDKit could not
embed 7 of the H2 rows and chematic read every MOL block RDKit read. Both
held-out sets passed the pre-registered criterion and are now used.

Per-run JSON: [h1-pdb-recent-ligands.json](h1-pdb-recent-ligands.json),
[h2-rdkit-js-candidates-0-999.json](h2-rdkit-js-candidates-0-999.json).

No molecule in either set has more than one fragment, so GETAWAY on
disconnected molecules is covered only by the pinned RDKit values in
`crates/chematic-mol/tests/data/rdkit-3d-descriptors-2026.09.3.json`
(ammonia + ethanol). RDKit takes about 30 s on that molecule because its
loop runs to the `1e8` disconnected distance; chematic visits only the
distances that occur.

Reproduce:

```
python scripts/benchmarks/bench_rdkit_3d_descriptors.py \
  --sdf validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf --out h1.json
python scripts/benchmarks/bench_rdkit_3d_descriptors.py \
  --smi validation/benchmark_corpora/rdkit-js-browser-candidates-v1.smi \
  --start 0 --stop 1000 --out h2.json
```
