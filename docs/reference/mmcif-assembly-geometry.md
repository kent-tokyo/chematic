# Biological assemblies and chain geometry

Use `mmcif_chain_instances` to obtain the coordinates of a deposited
model or one of its registered biological assemblies. The assembly IDs
are available from `parse_mmcif_polymers(text)["assembly_ids"]`.

```python
from pathlib import Path

import chematic

text = Path("1STP.cif").read_text()
assembly = chematic.mmcif_chain_instances(text, model_num=1, assembly_id="1")
copies = [
    i for i, chain in enumerate(assembly["chains"]) if chain["label_asym_id"] == "A"
]
contacts = chematic.mmcif_chain_contacts(
    text, copies[0], copies[1], 4.0, model_num=1, assembly_id="1"
)
```

Each chain instance records its deposited label chain, operation IDs and
transformed atom coordinates in Å. Atom indices refer to the original
coordinate rows returned by `parse_mmcif_polymers`. Assembly operation
products apply their rightmost operation first. The expanded atom limit
defaults to the mmCIF parser's atom limit and can be set with `max_atoms`
in `mmcif_chain_instances`.

The contact function takes the indices of two distinct chain instances
from the same coordinate set. It returns one closest atom pair per
contacting residue pair and includes contacts exactly at the cutoff.
It considers all deposited alternative locations. Results include
source residue and atom indices together with label sequence positions,
when available.

## Superpose two chains

```python
text = Path("1D3Z.cif").read_text()
report = chematic.align_mmcif_chains(text, ("A", 1, None), text, ("A", 2, None))
print(report["rmsd_angstrom"])
```

Each selection contains a label chain, model number, and optional
alternate-location ID. The fit uses N, CA, C and O by default. Supply
`atom_names` for another atom set. Chains with identical registered
component sequences are paired by registration order. For other chains
supply `correspondence` as pairs of reference and mobile label sequence
positions.

The rotation and translation transform the mobile coordinates onto the
reference. Each residue reports its RMSD, exact source atom pairs and
requested atoms omitted because an observation was missing or
ambiguous. At least three noncollinear paired points are required.

In Rust, call `MmcifMacromolecule::coordinate_set` and then
`MmcifCoordinateSet::chain_contacts`. For superposition call
`MmcifMacromolecule::align_chain` with two selections and options.

[wwPDB operation expressions](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_pdbx_struct_assembly_gen.oper_expression.html) · [RCSB 1STP](https://www.rcsb.org/structure/1STP) · [RCSB 1D3Z](https://www.rcsb.org/structure/1D3Z)
