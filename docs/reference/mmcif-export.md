# Writing selections and environments

`MmcifStructure.to_mmcif` and `MmcifStructure.to_pdb` write a selection, or
an environment returned by `MmcifStructure.environments`, so that other
software can read it. Both return a report that lists what the output does
not carry.

```python
from pathlib import Path

import chematic

structure = chematic.MmcifStructure.from_text(Path("1STP.cif").read_text())
pockets = structure.environments(structure.select(component="BTN"), 4.0, assembly_id="1")

site = structure.to_mmcif(pockets[0], data_block="btn_site")
Path("btn_site.cif").write_text(site["text"])
for loss in site["losses"]:
    print(loss["code"], loss)

protein = structure.to_pdb(structure.select(kind="polymer"), allow_metadata_loss=True)
Path("protein.pdb").write_text(protein["pdb"])
```

## mmCIF

The mmCIF output keeps the label and author chain, residue, component and
atom identifiers separately, together with alternate locations, insertion
codes, entity IDs, occupancy, B factors, formal charges, model numbers,
the unit cell and the space group. Coordinates use enough digits to
round-trip exactly. Deposited connections (`covale`, `disulf`, `metalc`,
...) whose two partners are both written appear as `_struct_conn` rows.

`source_atom_indices` gives the source row of each output row, and
`operation_ids` gives its assembly operations.

## PDB

PDB output goes through the checked PDB writer (`mmcif_to_pdb_checked`).
Identifiers that do not fit PDB columns, such as chain IDs longer than one
character, residue numbers outside -999 to 9999 or colliding residues,
raise `ValueError` rather than being truncated or renumbered. Only model 1
is supported. Because PDB records always lose the separate identifier
namespaces, `allow_metadata_loss=True` is required. The report adds
`pdb_losses` (for example `identity_namespaces`, `numeric_rounding`) and
`max_coordinate_rounding_error`.

## Loss report

| Code | Meaning |
| --- | --- |
| `cut_connection` | a deposited connection has a partner outside the output, or a partner that needs a crystallographic symmetry operation |
| `unwritten_connection` | a complete connection with more than two partners is not written |
| `partial_residue` | only some rows of a source residue are written, for example one alternate conformer |
| `renamed_chain` | an assembly copy received new chain IDs (`label_asym_id` + `-` + operations, such as `B-2`; the author chain ID likewise) |
| `transformed_coordinates` | coordinates are those of an assembly copy |
| `renumbered_serials` | atom serials were renumbered because a source row is written more than once |
| `structure_metadata` | entity, sequence, secondary-structure and assembly categories are not written |
| `unhandled_atom_site_columns` | `_atom_site` columns that the reader does not model |

When an environment contains copies made by different assembly operations,
every copy is renamed, including the copy made by operation 1. A deposited
model environment keeps its chain IDs.

In Rust, use `MmcifMacromolecule::export_selection` or
`export_environment` to get an `MmcifExport`, then `to_mmcif` or `to_pdb`.

## Validation

- Re-reading the mmCIF output reproduces every label and author identifier,
  coordinate, serial, occupancy, B factor, charge and model exactly for the
  1AKE AP5 site, a 1STP assembly site with renamed copies, whole and
  partial crambin chains, a 4INS zinc site and three 1D3Z models. Kept
  disulfides and zinc coordination resolve to the same output rows.
- gemmi 0.7.5 and Biopython 1.88 read the 1STP site mmCIF with every atom
  and its coordinates, and read the crambin PDB output with atom names and
  coordinates within PDB rounding. The Python tests run these checks when
  the two packages are installed.
