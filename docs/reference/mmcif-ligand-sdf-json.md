# Ligand SDF and structure JSON

## Ligand SDF

`MmcifStructure.ligand_sdf` writes one observed ligand residue as an SDF
record. The graph comes from the Chemical Component Dictionary (CCD) entry,
and the coordinates are the deposited ones.

```python
from pathlib import Path

import chematic

structure = chematic.MmcifStructure.from_text(Path("1AKE.cif").read_text())
ccd = Path("AP5.cif").read_text()
[residue] = structure.select(label_chain="C").residue_indices

report = structure.ligand_sdf(residue, ccd, alt_id="A", allow_stereo_loss=True)
Path("ap5.sdf").write_text(report["sdf"])
```

CCD atoms are matched to the residue's rows by atom name, and element and
charge must agree (see `extract_mmcif_ligand`). Hydrogens without a
deposited position are left out and listed in `omitted_hydrogen_ids`;
their heavy neighbors keep the implicit hydrogen count, so the written
graph is the CCD graph without those hydrogens. A heavy atom without a
deposited position raises `ValueError`, because it has no coordinates to
write. Aromatic CCD rings are written in Kekulé form.

The record name is `component_chain_number` (for example `AP5_A_215`), and
SD properties record `mmcif_component`, `mmcif_label_asym_id`,
`mmcif_auth_asym_id`, `mmcif_auth_seq_id`, `mmcif_model_num`,
`mmcif_alt_id`, `mmcif_atom_rows` (source atom rows) and `ccd_atom_ids`.
The report also gives `source_atom_indices`, `ccd_atom_ids`, `stereo_lost`,
`covalent_connection_ids` (deposited links to atoms outside the ligand,
not written) and the written `mol`.

When CCD stereochemistry cannot be assigned, `allow_stereo_loss=True` is
required. A reader that perceives tetrahedral parity from 3D coordinates
then assigns it from the deposited geometry.

In Rust, use `MmcifStructure::ligand_sdf`.

## JSON

`MmcifStructure.to_json(selection)` and
`MmcifStructure.environments_json(selection, ...)` return JSON documents
with schema `chematic.mmcif-environment/1`. `environments_json` takes the
same options as `environments` and returns an array with one document per
copy of the selection. In a selection document every atom and residue is a
query member.

| Key | Content |
| --- | --- |
| `schema`, `model_num`, `assembly_id`, `operation_ids` | document identity |
| `instances` | chain copies: `label_asym_id`, `operation_ids` |
| `residues` | `instance`, `residue_index`, model, label and author chain, sequence, insertion code and component IDs, `entity_id`, `kind`, `polymer_type`, `in_query`, `nearest` (`query_atom_index`, `neighbor_atom_index`, `distance_angstrom`), `secondary_structure` (`id`, `kind`) |
| `atoms` | `instance`, `atom_index`, `residue` (position in `residues`), `serial`, label and author atom names, `alt_id`, `element`, `x`, `y`, `z`, `occupancy`, `b_iso`, `formal_charge`, `in_query`, `distance_angstrom` |
| `connections` | `id`, `kind`, `operation_ids`, `endpoint_atom_indices`, `symmetry`, `present`, `complete` |

Indices are zero-based source rows and residues of `structure.document()`.
Coordinates are written with full binary64 precision.

In Rust, use `MmcifMacromolecule::environment_json`, `selection_json` and
`selection_environment`.

## Validation

- 1AKE AP5 (both copies): the SDF re-read by chematic has the same atoms,
  connectivity and, apart from stereo perceived from 3D, the same canonical
  SMILES as the CCD graph without hydrogens. Coordinates match the
  deposited rows within the V2000 precision of 5e-5 Å.
- RDKit 2026.09.3 reads the same records with formula C20H29N10O22P5,
  the deposited coordinates and the SD properties. The Python test runs this
  check when RDKit is installed.
- The 1STP environment JSON lists the same atoms, residues, kinds and
  nearest distances as the environment objects.
