# Scaffold-based dataset splitting

`chematic.scaffold_split` groups molecules by their Bemis–Murcko scaffold and
assigns whole groups to train, validation and test partitions.

```python
import chematic

result = chematic.scaffold_split(
    ["c1ccccc1", "Cc1ccccc1", "C1CCCCC1", "CCO"],
    fractions=(0.8, 0.1, 0.1), seed=42,
)
print(result["train"], result["validation"], result["test"])
print(result["sizes"], result["scaffold_count"])
```

Results are indices into the original input. Invalid SMILES raise `ValueError`
with their index. Molecules with no rings share the empty scaffold. Fractions
must be finite, nonnegative and sum to one. Whole groups are assigned largest
first to the partition with the greatest remaining target capacity. Therefore
the actual sizes may differ substantially from the requested fractions,
especially for large groups. The seed changes the order of equally sized groups.

Scaffolds use chematic's stable canonical SMILES key. Inputs outside that key's
documented domain are rejected. The key's self-stability check is not proof of
universal molecular identity. Scaffold splits limit overlap under this key and
do not establish that train and test sets are chemically independent.
