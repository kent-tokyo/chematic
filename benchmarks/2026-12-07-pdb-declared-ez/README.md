# Declared double-bond stereo in exposed PDB ligands

This development check extends the [19-ligand geometry screen](../2026-12-06-pdb-stereo-geometry/README.md), which contained no declared double-bond stereo. It selects all 10 records whose input SMILES has a declared E/Z or cis/trans bond from the previously inspected 300-ligand PDB SDF. These molecules are exposed evaluation data, not a new holdout. Selection is based on the input graph, not on the outcome of either arm. There are 10 declared double bonds and five declared tetrahedral atoms across the 10 graphs; none has an isotope label or formal charge.

Published chematic 1.3.0 and RDKit 2026.09.3 macOS arm64 CPython 3.13 wheels were used. For each seed and arm, the existing screen requests 50 ETKDGv3 candidates, optimizes with MMFF94 for up to 500 iterations, ranks by convergence and energy, and applies post-minimum symmetry-aware pruning to return at most 10. Each arm generates its own ensemble. The stereo verifier uses RDKit to infer stereo from the generated heavy-atom coordinates and compares this with the input declarations; it also screens distant heavy-atom contacts as described in the previous screen. All 10 graphs passed its atom-index and bond-type mapping check. Each arm returned a converged MMFF94 ensemble for all 10 inputs.

| Seed | Arm | Conformers | E/Z contradictions | E/Z unevaluable | Any declared stereo contradiction | Close heavy-atom contact |
|---|---|---:|---:|---:|---:|---:|
| 42 | RDKit post-minimum | 65 | 0 | 0 | 0 | 0 |
| 42 | chematic compact | 65 | 0 | 0 | 0 | 0 |
| 43 | RDKit post-minimum | 66 | 0 | 0 | 0 | 0 |
| 43 | chematic compact | 66 | 0 | 0 | 0 | 0 |

All returned conformers converged, and no declared atom stereo was unevaluable. Counts are conformers, not independent molecules. This small, already exposed set cannot establish general inversion rates or superiority. The shared RDKit verifier is not an independent stereo oracle. It does not assess undeclared or axial stereo, hydrogen contacts, bond geometry, or full steric validity; it does not retain coordinates in the result files. The 12 existing verifier and screen tests include a synthetic double-bond inversion. This screen does not measure crystal-pose recovery, time or memory.

`select.py` checks the SHA-256 of the original 300-record SDF before selecting. `selected.sdf.gz` contains the 10 selected records; its uncompressed SHA-256 is `a27023d89ee108a7f6abcb06fbaf522bd6606fd71786c303a15ddeb08a6c7f14`. Uncompressed results `seed42.json.gz` and `seed43.json.gz` have SHA-256 `955203f2cf2e874ac2741cb11529f23647bdf78bfc7a69a2f84022374d99c9a7` and `1af68bafd8a6472a95cc2b16be0b392972e05de2cbc4d2f60a56a1750f6fb2b8`, respectively. They record the scripts and loaded extension hashes, per-molecule outcomes and per-conformer screening results. The chematic and RDKit wheels have SHA-256 `31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590` and `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`; the loaded extension hashes match the previously verified public wheels.

```sh
gzip -dc benchmarks/2026-12-07-pdb-declared-ez/selected.sdf.gz > /tmp/pdb-declared-ez.sdf
python scripts/benchmarks/bench_3d_geometry_screen.py /tmp/pdb-declared-ez.sdf \
  --output /tmp/ez42.json --confs 50 --seed 42 --timeout 120
python scripts/benchmarks/bench_3d_geometry_screen.py /tmp/pdb-declared-ez.sdf \
  --output /tmp/ez43.json --confs 50 --seed 43 --timeout 120
```

Selection can be repeated with `python benchmarks/2026-12-07-pdb-declared-ez/select.py ORIGINAL_300.sdf OUTPUT.sdf` using RDKit 2026.09.3. This is an exploratory check and the result must not be treated as an unused-data gate for a later candidate.
