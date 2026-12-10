# Local environments in complexes

`MmcifStructure.environments` returns a selection together with the atoms
and residues around it. It works on a deposited model or on a biological
assembly rebuilt from the deposited operations, and returns one result per
copy of the selection.

```python
from pathlib import Path

import chematic

structure = chematic.MmcifStructure.from_text(Path("1STP.cif").read_text())
biotin = structure.select(component="BTN")

pockets = structure.environments(biotin, 4.0, assembly_id="1")
for pocket in pockets:
    print(pocket["operation_ids"], len(pocket["residues"]))
```

1STP deposits one streptavidin subunit with one biotin. Assembly 1 applies
four operations, so the call above returns four environments, one per
biotin, and each pocket includes Trp120 from a neighboring subunit.

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `cutoff` | 4.0 | inclusive distance in Å |
| `model` | 1 | deposited model |
| `assembly_id` | `None` | rebuild this assembly; `None` uses the deposited model |
| `include_water` | `True` | consider water residues as neighbors |
| `include_metals` | `True` | consider metal-ion residues as neighbors |
| `whole_residues` | `True` | keep every row of a residue with any atom in range; `False` keeps only the atoms in range |
| `among` | `None` | restrict neighbor rows to another selection |
| `max_atoms` | parser limit | limit on the expanded assembly |

Copies of the selection are grouped by their assembly operation IDs.
Residues that hold a selected row in the same copy are query residues and
are never neighbors. Other copies of the same residues are ordinary
neighbors. Only atoms of the chosen model are used.

## Result

| Key | Content |
| --- | --- |
| `operation_ids` | operations that produced this copy of the selection |
| `instances` | the chain copies used: `label_asym_id` and `operation_ids` |
| `atoms` | `instance`, source `atom_index`, copy `coordinates`, `in_query`, `distance_angstrom` to the nearest query atom |
| `residues` | `instance`, source `residue_index`, `kind`, `in_query`, `nearest` pair (same keys as `mmcif_residue_contacts`), `secondary_structure` as `(id, kind)` |
| `connections` | deposited `_struct_conn` rows touching the environment: `id`, `kind` (`covale`, `disulf`, `metalc`, ...), `operation_ids`, `endpoint_atom_indices`, `present` per endpoint and `complete` |

`atom_index` and `residue_index` are the zero-based source rows and
residues of `structure.document()`, so each atom of a copy maps back to the
deposited atom. A connection endpoint with a nonidentity deposited symmetry
code is reported as not present, because the partner is not in the same
copy. An incomplete connection marks a bond that the environment cuts.

In Rust, use `MmcifMacromolecule::environments` with
`MmcifEnvironmentOptions`.

## Validation

- 1STP assembly 1: for each of the four biotins, the neighbor residues and
  their nearest distances agree with an exhaustive all-atom scan of the
  assembly file distributed by the PDB (3-decimal coordinates, 0.002 Å
  tolerance), and every environment atom matches its counterpart there
  within 0.001 Å.
- 1AKE: the AP5 environment reproduces the 50 residues and nearest pairs of
  `mmcif_residue_contacts`. With `whole_residues=False` the atoms equal an
  exhaustive scan.
- 4INS: zinc coordination rows are complete when the partner is present,
  and symmetry-generated partners are reported as absent. 1CRN checks
  secondary-structure ranges and a complete disulfide.
