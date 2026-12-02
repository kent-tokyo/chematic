# Registered polymer sequences in mmCIF

Use `parse_mmcif_polymers` to inspect registered protein, DNA, and RNA
positions alongside the coordinates from one deposited model. Positions are
keyed by the PDB label sequence number. A position can have several
registered component IDs and several observed residue variants.

```python
from pathlib import Path

import chematic

text = Path("1STP.cif").read_text()
document = chematic.parse_mmcif_polymers(text, model_num=1)
chain, = (chain for chain in document["chains"] if chain["label_asym_id"] == "A")
positions = chain["positions"]
if positions is not None:
    missing = [p["label_seq_id"] for p in positions if not p["atom_indices"]]
    print(len(positions), len(missing))  # 159, 38
    print(document["source"]["atoms"][next(p["atom_indices"][0]
          for p in positions if p["atom_indices"])])
```

Each position carries its sequence-scheme aliases, including the mmCIF
`pdb_seq_num`, `auth_seq_num`, insertion code, and author chain identifier.
The `residue_indices` and `atom_indices` are zero-based offsets into
`source["residues"]` and `source["atoms"]`. The original author sequence
identifier is available as `source["residues"][index]["auth_seq_id"]`,
including text identifiers such as `10A`. The legacy numeric atom record's
`res_seq` uses the label sequence as a fallback for text identifiers.

`positions` is `None` when the file lacks registered positions for the
chain. `observed_residue_indices` lists observed polymer residues even
when registration is unavailable. An empty atom index list at a registered
position means the selected model contains no observed atom rows there.
The canonical sequence, when present, is read from the file.

In Rust, call `chematic_mol::parse_mmcif_macromolecule` and then
`polymer_chains(model_num)`. Retrieve the corresponding source document
through `structure().document()`.

[wwPDB polymer sequence and nomenclature mapping](https://mmcif.wwpdb.org/docs/user-guide/guide.html) · [RCSB 1STP](https://www.rcsb.org/structure/1STP)
