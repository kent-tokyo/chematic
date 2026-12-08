# Molecular graph features

`chematic.molecular_graph_batch([mol1, mol2, ...])` creates model-independent
NumPy arrays for stored molecular graphs. Schema `chematic-graph-v1` fixes the
following integer columns and codes; it does not depend on a machine-learning
framework or perform training.

| Result | Shape | Meaning |
|---|---|---|
| `atom_features` | `(N, 6)` | One row per atom, in input molecule and atom order |
| `edge_index` | `(2, E)` | Source row, then target row; two directed edges per bond |
| `edge_features` | `(E, 2)` | Bond type and stored direction for each corresponding edge |
| `graph_ptr` | `(molecules + 1,)` | Start atom index per molecule, plus final total |

All four arrays are `int64`. `schema_version`, `atom_columns` and
`bond_columns` are returned alongside them. No bond is created between input
molecules. Edges are ordered by source, target and original bond index within
each molecule.

Atom columns, in order: atomic number (wildcard = 0), isotope mass number
(unspecified = 0), formal charge, aromatic flag (0/1), explicit bracket
hydrogen count (unspecified = -1), and explicit graph degree. This does not
infer implicit hydrogens. A wildcard is not misrepresented as carbon.

Bond type codes are: 1 single, 2 double, 3 triple, 4 quadruple, 5 aromatic,
6 up, 7 down, 8 zero, 9 dative, 10 query-any, 11 query-single-or-double,
12 query-single-or-aromatic, and 13 query-double-or-aromatic. For dative and
up/down bond orders, `stored_direction` is +1 along the stored atom1→atom2
orientation and -1 in reverse; it is 0 for other orders. This records the bond
object's order and orientation only. Atom chirality, CIP assignments, and
stereo stored separately from the bond order are not represented by v1. Do not
interpret the direction field as an assigned stereochemical descriptor.

The Python binding accepts a list of at most 1,024 `Mol` objects, with a
combined maximum of 100,000 atoms and 1,000,000 directed edges. Exceeding a
limit returns an error without a partial batch. Rust callers can choose limits
through `chematic_fp::graph_features::GraphLimits`.
