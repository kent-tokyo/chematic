# Ligands and residue contacts from mmCIF

Use a deposited PDBx/mmCIF file and the wwPDB Chemical Component Dictionary
(CCD) record for the ligand. Both APIs use zero-based residue and atom row
indices. Residues retain both PDB-assigned `label_*` and author-provided
`auth_*` identifiers, including model, sequence number, and insertion code.
The structure view includes proteins, DNA, RNA, carbohydrates, water, and
ions when their atom rows carry the residue identifiers required by the parser.
[wwPDB identifiers](https://www.rcsb.org/docs/general-help/identifiers-in-pdb)

## Select a residue and find its atoms

This example uses 1AKE and its AP5 CCD record. Author chain A corresponds
to label chain C for this AP5 instance. The example selects alternate
location A and includes the atoms shared by all locations.

```python
from pathlib import Path
import chematic

text = Path("1AKE.cif").read_text()
ccd = Path("AP5.cif").read_text()
structure = chematic.parse_mmcif_structure(text)
index, = (
    i for i, row in enumerate(structure["residues"])
    if row["model_num"] == 1
    and row["label_asym_id"] == "C"
    and row["auth_asym_id"] == "A"
    and row["auth_seq_id"] == "215"
    and row["label_comp_id"] == "AP5"
)
source_atoms = [
    structure["atoms"][i] for i in structure["residues"][index]["atom_indices"]
]
```

## Search the ligand graph

```python
report = chematic.extract_mmcif_ligand(
    text, index, ccd, alt_id="A", allow_stereo_loss=True
)
for match in report["mol"].find_matches("[P]-[O]-[P]"):
    print([report["observations"][atom] for atom in match])
```

The graph takes its atoms, bonds, and formal charges from the CCD. Each
observed atom matches the template by label atom name, falling back to the
author name if the label is absent. The element and any supplied
`_atom_site.pdbx_formal_charge` must agree with the CCD. The result's
`observations` list follows graph atom order and contains either
`(source_atom_index, (x, y, z))` in Å or `None` for an unobserved atom.
`missing_heavy_atom_ids` identifies missing heavy atoms. CCD hydrogens
also remain in the graph and often have no experimental coordinates.

Supply `alt_id` when the selected residue has multiple alternative locations.
A single alternate location is selected automatically. The graph projection
requires `allow_stereo_loss=True` to accept missing graph stereo when the CCD
describes a stereochemical assignment. `stereo_lost` records that outcome.
Deposited covalent links compatible with the selected residue and location
are reported as `covalent_connection_ids`. The graph represents the isolated
CCD component and contains only its template bonds. Missing identifiers in
a link can make it compatible with more than one residue instance.
[wwPDB Chemical Component Dictionary](https://www.wwpdb.org/data/ccd) · [wwPDB structure connections](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/struct_conn.html)

## Inspect neighboring residues

```python
for contact in chematic.mmcif_residue_contacts(text, index, 4.0, alt_id="A"):
    residue = structure["residues"][contact["residue_index"]]
    print(residue["label_comp_id"], residue["auth_seq_id"], contact)
```

The cutoff is inclusive in Å. Contacts use the deposited coordinates in
the selected model and report the closest atom pair for each other residue.
Neighboring alternate atoms are considered individually. The two source
indices identify the exact conformations involved. Contacts measure
Cartesian proximity and use the deposited coordinate set as supplied.

In Rust, use `chematic_mol::parse_mmcif_structure`. Inspect the indices
through `MmcifStructure::document()`, then call `extract_ligand` with a
parsed `CcdComponent` or call `residue_contacts` directly. The existing
[residue reader's identity requirements](mmcif-residue-identity.md#strict-boundaries)
also apply to this coordinate workflow. The parser reads the first data
block.
