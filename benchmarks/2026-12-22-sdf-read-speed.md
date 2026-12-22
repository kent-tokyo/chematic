# 3D SDF read speed: 1.3.10, before and after

Date: 2026-12-22. Host: 4-core Linux x86-64 cloud container, CPython 3.13.
All three builds use the same settings (`--release`, LTO off, 16 codegen units),
so the numbers compare sources, not build settings. Published wheels differ.

Corpora: `validation/benchmark_corpora/pdb-ligands-2021h1-v6.sdf` and
`pdb-ligands-2021h2-v4.sdf` (300 molecules each). Builds ran alternately for 5
rounds of 25 repetitions, pinned to one core; the table gives the minimum CPU
time in ms. `before` is `1a9fb8e1a` (1.3.11 plus #2415).

| Lane | Set | 1.3.10 | before | after | after / 1.3.10 |
|---|---|---:|---:|---:|---:|
| `from_mol_block` | 2021H1 | 104.5 | 116.9 | 101.8 | 0.97 |
| `from_mol_block` | 2021H2 | 110.5 | 127.0 | 112.3 | 1.02 |
| `convert_format` MOL to SMILES | 2021H1 | 227.5 | 256.9 | 122.6 | 0.54 |
| `convert_format` MOL to SMILES | 2021H2 | 230.6 | 269.1 | 134.5 | 0.58 |

Output check: 17,200 results (`from_mol_block`, `convert_format` to SMILES and
MOL over every PDB ligand set, and a SMILES to MOL to SMILES round trip over the
rdkit-js 10k set) are byte-identical between `before` and `after`.
