# Deposited mmCIF connections

Use `mmcif_deposited_connections` to read the `_struct_conn` records in an
mmCIF file and look up each partner's source rows in one deposited model.
For example, 4INS describes disulfide bonds and zinc coordination.

```python
from pathlib import Path

import chematic

text = Path("4INS.cif").read_text()
source = chematic.parse_mmcif_polymers(text)["source"]
zinc = next(i for i, residue in enumerate(source["residues"])
            if residue["label_asym_id"] == "E")
for connection in chematic.mmcif_deposited_connections(text, residue_index=zinc):
    for endpoint in connection["endpoints"]:
        print(connection["kind"], endpoint["label_comp_id"], endpoint["label_atom_id"],
              endpoint["symmetry"], endpoint["atom_indices"])
```

Omit `residue_index` to inspect every connection. A residue filter uses the
partner identifiers, so a connection can still appear when the named atom
is missing. A residue index must belong to the selected `model_num`.
Source indices are zero-based. Each endpoint's `atom_indices` can be joined
to `source["atoms"]` and contains all candidates that match the supplied
identifiers. An empty list means no coordinate match. More than one row
means the reference is ambiguous, for example when alternate positions
are present and the connection does not specify one.

`requires_symmetry` is false for the identity code `1_555` (also written `1`), true for an
explicit nonidentity code and `None` when the symmetry field is missing.
Atom indices always refer to the original rows before application of any
crystallographic symmetry. The API exposes the deposited code so that an
application can distinguish a link to a symmetry mate from a link within
the deposited coordinates.

In Rust, use `MmcifMacromolecule::deposited_connections`.

[wwPDB connection records](https://mmcif.wwpdb.org/docs/user-guide/resources/ligands.html) · [RCSB 4INS](https://www.rcsb.org/structure/4INS)
