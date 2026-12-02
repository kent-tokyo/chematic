# Deposited mmCIF secondary structure

Use `mmcif_secondary_structure` to inspect backbone conformation ranges
(`_struct_conf`) and beta-sheet strands (`_struct_sheet_range`). The following
example looks up the annotation for position 4 in the deposited chain A of
crambin.

```python
from pathlib import Path

import chematic

text = Path("1CRN.cif").read_text()
ranges = chematic.mmcif_secondary_structure(text, label_asym_id="A", label_seq_id=4)
print([(row["kind"], row["sheet_id"]) for row in ranges])  # [('strand', 'S1')]
```

Omit the position to list all ranges for a chain. Omit both filters to
list all ranges in the file. Endpoints are inclusive and use the label
namespace. Conformation rows retain their original type. Sheet rows
carry a sheet ID and a strand ID (`id`). If multiple ranges cover a position,
the query returns each one. An empty result for a position means it has
no applicable deposited annotation. Position queries use intervals within
a single chain and work even if the corresponding atom rows are missing.

To annotate a residue contact, take the contacted residue from
`parse_mmcif_polymers(text)["source"]["residues"]` using the contact's
`residue_index`. Use its `label_asym_id` and `label_seq_id` as the query
arguments when both are present. The same lookup applies to the residue
at either endpoint of a [deposited connection](mmcif-deposited-connections.md).

In Rust, use `MmcifMacromolecule::secondary_structure` to read the original
ranges and `MmcifMacromolecule::secondary_structure_at` to query a position.

[wwPDB backbone conformation](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/struct_conf.html) · [wwPDB sheet strand ranges](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/struct_sheet_range.html) · [RCSB 1CRN](https://www.rcsb.org/structure/1CRN)
