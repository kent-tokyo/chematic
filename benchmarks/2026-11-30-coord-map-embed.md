# Core-constrained embedding: chematic versus RDKit 2026.09.2

This record checks the new `coordMap` and `ConstrainedEmbed` ports
([reference](../docs/reference/constrained-embedding.md)) against RDKit
2026.09.2 on 12 molecule–core pairs.

## Setup

- chematic built from this branch (version string 1.2.9) and `rdkit==2026.9.2`
  from PyPI, CPython 3.13, Linux x86-64 cloud host, one thread.
- Script: [`compare_coord_map_embed.py`](../scripts/benchmarks/compare_coord_map_embed.py)
  (SHA-256 `06022d74…6ed3507`); raw rows in
  [JSON](2026-11-30-coord-map-embed.json).
- For each pair, RDKit embeds the whole molecule (seed 7) and the core atoms'
  positions at the core's substructure match become the map. Then both
  toolkits run `EmbedMolecule(coordMap=..., randomSeed=42)` and
  `ConstrainedEmbed(randomseed=2342)` with and without tethers.
- "Core error" is the largest difference between a mapped pair's embedded
  distance and its map distance. "Coord diff" is the largest coordinate
  difference between the two `EmbedMolecule(coordMap=...)` results.

## Results

| Molecule | Core | Mapped | Core error, Å (chematic / RDKit) | Coord diff, Å | EmbedRMS, tethers | EmbedRMS, no tethers |
|---|---|---:|---:|---:|---:|---:|
| `c1ccccc1CCO` | `c1ccccc1` | 6 | 0.011 / 0.011 | 6.1e-05 | 0.0246 / 0.0246 | 0.0198 / 0.0201 |
| `c1ccccc1C(=O)NCC` | `c1ccccc1C(=O)N` | 9 | 0.034 / 0.034 | 4.4e-03 | 0.0250 / 0.0251 | 0.1696 / 0.1696 |
| `CC(=O)Nc1ccc(O)cc1` | `c1ccccc1` | 6 | 0.012 / 0.012 | 3.8e-08 | 0.0238 / 0.0239 | 0.0186 / 0.0192 |
| `CC(C)Cc1ccc(cc1)C(C)C(=O)O` | `c1ccccc1` | 6 | 0.007 / 0.007 | 3.6e-03 | 0.0177 / 0.0178 | 0.0140 / 0.0140 |
| `OC(=O)c1ccccc1OC(C)=O` | `c1ccccc1C(=O)O` | 9 | 0.033 / 0.033 | 2.0e-07 | 0.0290 / 0.0292 | 0.0706 / 0.0404 |
| `CN1CCC[C@H]1c1cccnc1` | `c1cccnc1` | 6 | 0.010 / 0.010 | 1.6e-01 | 0.0217 / 0.0217 | 0.0170 / 0.0170 |
| `c1ccc2[nH]ccc2c1CCN` | `c1ccc2[nH]ccc2c1` | 9 | 0.011 / 0.009 | 1.2e+00 | 0.0300 / 0.0300 | 0.0243 / 0.0244 |
| `CCOC(=O)C1CCN(C)CC1` | `C1CCNCC1` | 6 | 0.080 / 0.080 | 1.6e-02 | 0.1431 / 0.1431 | 0.2036 / 0.2036 |
| `C/C=C/c1ccccc1` | `C/C=C/c1ccccc1` | 9 | 0.048 / 0.048 | 1.9e-03 | 0.0311 / 0.0311 | 0.1118 / 0.1117 |
| `CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O` | `C1CCC2CCCC2C1` | 9 | 0.047 / 0.047 | 3.9e-02 | 0.1217 / 0.1217 | 0.1022 / 0.1022 |
| `COc1ccc2nc(S(=O)Cc3ncc(C)c(OC)c3C)[nH]c2c1` | `c1ccc2[nH]cnc2c1` | 9 | 0.015 / 0.015 | 4.8e-01 | 0.0332 / 0.0332 | 0.0253 / 0.0253 |
| `CC(C)NCC(O)COc1cccc2ccccc12` | `c1cccc2ccccc12` | 10 | 0.016 / 0.016 | 5.3e-01 | 0.0324 / 0.0326 | 0.0228 / 0.0236 |

The core error agrees in all 12 pairs (within 0.002 Å) and the tethered
`EmbedRMS` within 0.0002 Å. Without tethers 11 of 12 agree within 0.001 Å;
aspirin reaches a different UFF minimum (0.071 versus 0.040 Å).

The core is not reproduced exactly by either toolkit: the map fixes bounds
before smoothing, but ETKDG's other terms leave 0.01–0.08 Å, and
`ConstrainedEmbed` reduces the RMS to 0.02–0.20 Å.

Coordinates are identical (below 1e-4 Å) for 3 pairs and within 0.005 Å for 3
more. The rest drift apart in the same way as unconstrained ETKDG for these
molecules (for example omeprazole: 5.1 Å without a map at seed 42; see the
[3D-by-category record](2026-11-29-3d-categories-v128.md) boundaries). An
early run without the constrained-pair term of RDKit's ETKDG force field
showed core errors of 0.001 Å where RDKit had 0.034 Å; that term is now
ported, which is why the core error is the check used here.

## Boundaries

- 12 hand-picked pairs, one template seed, one host. Not holdout evidence.
- `useRandomCoords=True`, which RDKit combines with the map to fix the mapped
  atoms during the first minimization, is not ported. Multi-fragment molecules
  raise instead of ignoring the map.
- The unit tests that compare with RDKit run only against RDKit 2026.09;
  CI's pinned 2026.03 builds different ETKDG bounds.

## Reproduction

```bash
python -m venv env && env/bin/pip install maturin rdkit==2026.9.2 numpy
(cd crates/chematic-py && VIRTUAL_ENV=$PWD/../../env ../../env/bin/maturin develop --release)
env/bin/python -I scripts/benchmarks/compare_coord_map_embed.py --output out.json
```
