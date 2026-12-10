# Reusable mmCIF structures and selections

`MmcifStructure` parses a PDBx/mmCIF data block once and keeps it in
memory, so that selections, contacts and other analyses do not re-read the
text. Every selection is a set of zero-based source `_atom_site` rows, so
results always map back to the deposited atoms, residues and identifiers
returned by `parse_mmcif_structure`.

```python
from pathlib import Path

import chematic

structure = chematic.MmcifStructure.from_text(Path("1STP.cif").read_text())

proteins = structure.select(polymer_type="protein")
chain_a = structure.select(chain="A")
ligands = structure.select(component="BTN")
pocket_ca = structure.select(residues=(43, 49), atom_name="CA")

contacts = structure.contacts(ligands, cutoff=4.0)
```

## Filters

All filters are combined with AND. String filters accept one value or a
list, and any listed value matches.

| Filter | Matches |
| --- | --- |
| `kind` | `"polymer"`, `"branched"`, `"ligand"`, `"water"` or `"metal"` |
| `polymer_type` | `"protein"`, `"dna"`, `"rna"`, `"hybrid"` or `"other"` |
| `chain` | author chain ID (`auth_asym_id`, or `label_asym_id` when absent) |
| `label_chain` | label chain ID (`label_asym_id`) |
| `residues` | author residue number or inclusive `(start, end)`; all insertion codes |
| `label_seq` | registered polymer position or inclusive `(start, end)` |
| `component` | label or author component ID |
| `atom_name` | label or author atom name |
| `element` | element symbol |
| `model` | one model number; default every model |
| `alt_id` / `first_alt` | default keeps every alternate location; `alt_id="A"` keeps unlabelled rows and `A`; `first_alt=True` keeps the first code of each residue |

The molecule kind comes from `_entity.type` (`polymer`, `branched`,
`water`; other non-polymer residues are `ligand`, or `metal` when every
atom is a metal). The polymer type comes from `_entity_poly.type`. When
these categories are absent, water component names, `label_seq_id` and
standard residue names are used instead. `structure.molecule_kind(i)` and
`structure.polymer_type(i)` report the class of residue `i`.

Selections support `|` (union), `&` (intersection) and `-` (difference),
`len()`, `in`, iteration over atom rows, `atom_indices` and
`residue_indices`. Selections from different `MmcifStructure` objects
cannot be combined.

## Contacts

`structure.contacts(selection, cutoff=4.0, among=None)` returns the
nearest atom pair for each residue that has an atom within the inclusive
cutoff of the selection. Residues containing a selected atom are not
neighbors, and only atoms of the same model are compared. `among` limits
the neighbor atoms to another selection. Ties are broken by (distance,
query row, neighbor row). The result keys are those of
`mmcif_residue_contacts`, and a single-residue, single-conformer selection
returns exactly the same list.

In Rust, the same operations are `MmcifMacromolecule::select`,
`selection_residues` and `selection_contacts`, with `MmcifSelectionQuery`
and `MmcifSelection`.

## Validation

- 1AKE: the AP5 selection in label chain C with alternate location A
  reproduces the 50 contacts of `mmcif_residue_contacts` exactly, and a
  selection of both AP5 residues agrees with an exhaustive all-pairs scan
  at 4.5 Å.
- 1STP: protein, biotin and water selections have 901, 16 and 84 atoms and
  together cover every coordinate row.
- 1D3Z, 1EHZ and 1AAY check model filters and DNA, RNA, protein and zinc
  classification.

## Repeated analysis

The example `crates/chematic-mol/examples/mmcif_selection_reuse.rs`
repeats one ligand contact query 200 times, either re-parsing the text for
each call as the text-based functions do, or reusing one parsed structure.
Measured on 2026-12-10 on a 4-core Linux x86-64 cloud host, release build,
one process per mode (peak RSS from `VmHWM`):

| Entry | Re-parse per query | Reuse one structure | Peak RSS re-parse / reuse |
| --- | --- | --- | --- |
| 1AKE (3,804 atoms) | 4.39 ms | 0.42 ms | 11.0 MB / 8.6 MB |
| 1STP (1,001 atoms) | 1.25 ms | 0.07 ms | 5.2 MB / 4.5 MB |

The reused time includes running the selection query on every call.
