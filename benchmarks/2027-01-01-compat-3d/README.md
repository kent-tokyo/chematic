# 3D programs under `rdkit_compat` against RDKit (2027-01-01)

The same Python program ran on RDKit 2026.09.3 and on `chematic.rdkit_compat`,
for 300 molecules of 5 to 40 heavy atoms taken at even steps from
`rdkit-js-browser-10k-v1.smi`. This is a development set, not a holdout.

For each molecule the program adds hydrogens, embeds three conformers
(ETKDGv3, seed 42), optimizes them with UFF and with MMFF94, removes the
hydrogens and aligns. Statuses, energies, RMSDs, scores and every coordinate are
compared, with a tolerance of 1e-3.

| Step | Compared | Different | Largest difference |
|---|---:|---:|---:|
| `EmbedMultipleConfs` | 300 | 0 | 0 |
| `UFFOptimizeMoleculeConfs` | 297 | 0 | 0 |
| `MMFFOptimizeMoleculeConfs` | 295 | 0 | 0 |
| `RemoveHs` (conformers) | 300 | 0 | 0 |
| `CalcRMS`, `GetBestRMS`, `GetAllConformerBestRMS` | 300 | 0 | 0 |
| `AlignMolConformers` | 300 | 0 | 0 |
| `GetConformerRMSMatrix` | 300 | 0 | 3.3e-16 |
| `AlignMol`, `GetBestRMS`: Murcko scaffold onto its parent | 259 | 0 | 0 |
| `rdShapeAlign.AlignMol`: previous molecule onto this one | 294 | 0 | 0 |

Molecules without force-field parameters skip that force field. Molecules
without a matching scaffold skip the scaffold step, and metals without a shape
radius skip shape alignment; RDKit refuses those too.

Found on the way: RDKit's `MMFFOptimizeMoleculeConfs` leaves its molecule in
Kekulé form without aromatic flags. Shape colours computed from it afterwards
differ (9 of 100 molecules in a first run). The program therefore calls
`SanitizeMol` after MMFF on both sides; chematic does not change the molecule.

Source build of this branch (development profile), Linux x86-64, CPython 3.13.
The `chematic-ff` and `chematic-3d` sources are those of v1.4.2. Not measured
here: other seeds, other platforms, speed, and whether a conformer is the
experimental one. Counts: [result.json](result.json).

```sh
python scripts/checks/check_compat_3d_parity.py --limit 300 --output result.json
```
