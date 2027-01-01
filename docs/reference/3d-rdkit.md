---
description: "Conformer generation, molecular alignment and MMFF94/UFF optimization in chematic, compared with RDKit: what matches, runnable code, and what is missing."
---

# 3D structures: chematic and RDKit

chematic generates conformers, aligns molecules and optimizes structures with
MMFF94 and UFF. RDKit is not needed for these. The same functions are available
from Python, Rust and WebAssembly.

| Task | RDKit | chematic, Python | Measured agreement with RDKit 2026.09.3 |
|---|---|---|---|
| Conformer generation | `EmbedMolecule`, `EmbedMultipleConfs` (ETKDGv3) | `mol.rdkit_embed()`, `mol.rdkit_embed_multiple_confs(n)` | Same coordinates on [299 unseen PDB ligands](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md), three seeds, Linux and Windows |
| MMFF94 optimization | `MMFFOptimizeMolecule` | `mol.rdkit_mmff_optimize(coords)` | Same record: 297 of 297 molecules |
| UFF optimization | `UFFOptimizeMolecule` | `mol.rdkit_uff_optimize(coords)` | [297 of 297 molecules](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2027-01-01-compat-3d/README.md) |
| RMSD alignment | `AlignMol`, `GetBestRMS`, `CalcRMS`, `AlignMolConformers` | `mol.rdkit_align(...)`, `mol.rdkit_best_rms(...)`, `mol.rdkit_calc_rms(...)` | Same record: every comparison |
| Shape alignment | `rdShapeAlign.AlignMol` | `chematic.rdkit_shape_align(...)` | [1,297 of 1,297 unseen pairs](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-08-rdkit-shape-align/README.md) |
| Atom-type alignment | `GetO3A` (Open3DAlign) | `chematic.o3a_align(...)` | A separate method in the style of Open3DAlign; its results differ from RDKit's |

Agreement covers the molecules and seeds in each record. It shows compatibility,
not that a conformer is the right one.

## Keep the RDKit code

Change the import lines and the program runs on chematic. `UFF*`, `AlignMol` and
the other alignment names are in the source tree and will be in the release after
1.4.2; embedding and MMFF are in 1.4.2.

```python
# from rdkit import Chem
# from rdkit.Chem import AllChem, rdMolAlign, rdShapeAlign
from chematic.rdkit_compat import Chem
from chematic.rdkit_compat.Chem import AllChem, rdMolAlign, rdShapeAlign

def conformers(smiles, n):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, n, randomSeed=42)   # ETKDGv3
    return mol

ref, probe = conformers("CC(=O)Nc1ccc(O)cc1", 5), conformers("CC(=O)Nc1ccccc1", 1)
AllChem.MMFFOptimizeMoleculeConfs(ref)
AllChem.UFFOptimizeMolecule(probe)                      # 0 = converged

rdShapeAlign.AlignMol(ref, probe)                       # (0.935, 0.400) shape, colour
ref, probe = Chem.RemoveHs(ref), Chem.RemoveHs(probe)
rdMolAlign.AlignMol(probe, ref)                         # 1.018 Å
AllChem.GetAllConformerBestRMS(ref)                     # symmetry-aware RMSD matrix
```

RDKit prints the same numbers.

## With the native API

This runs on the published 1.4.2 wheel. Coordinates are plain lists that you
pass in and get back.

```python
import chematic

def conformer(smiles):
    mol = chematic.from_smiles(smiles).add_hydrogens()
    coords = mol.rdkit_embed(random_seed=42)                  # ETKDGv3
    status, energy, coords = mol.rdkit_mmff_optimize(coords)  # 0 = converged
    return mol, coords

ref, ref_xyz = conformer("CC(=O)Nc1ccc(O)cc1")
probe, probe_xyz = conformer("CC(=O)Nc1ccccc1")

status, energy, _ = probe.rdkit_uff_optimize(probe_xyz)
shape, color, moved = chematic.rdkit_shape_align(ref, ref_xyz, probe, probe_xyz)
print(round(shape, 3), round(color, 3))                       # 0.973 0.574

confs = ref.rdkit_embed_multiple_confs(5, random_seed=42)
ref.rdkit_all_conformer_best_rms(confs)                       # (1,0), (2,0), (2,1), ...
```

For poses close to crystal structures, start with `mol.pose_accuracy_conformers()`.
[Which Python 3D method to use](python-3d-methods.md)

## What to keep RDKit for

- `GetO3A` and `GetCrippenO3A` results, full ETKDGv4, and embedding options
  outside the [listed arguments](rdkit-compat-api.md).
- In `rdkit_compat`, molecules read from a Mol block or SDF have no conformer.
  Use `chematic.from_mol_block_with_coords_3d`, or add one with `AddConformer`.
- On macOS arm64, agreement was measured on a smaller
  [492-molecule sample](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-macos-arm64-3d-parity/README.md).
- chematic's DREIDING, ETKDGv4 all-in-one and molecular dynamics paths are
  experimental.

`rdkit_compat` refuses UFF when an atom has no parameters. RDKit leaves those
terms out and reports success. RDKit's MMFF optimization also leaves the molecule
in Kekulé form, which changes later `rdShapeAlign` colour scores until you call
`Chem.SanitizeMol`; chematic does not change the molecule.
