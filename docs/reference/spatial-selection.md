# Spatial selection

`select_within`, `spatial_contacts` and `nearest_atoms` operate on a
non-periodic `(N, 3)` float64 NumPy array and unique lists of atom indices.
The coordinate unit and cutoff unit must match. The input index order must
match the molecule or other structure that produced the selections.

```python
import numpy as np
import chematic

mol = chematic.from_smiles('COC')
xyz = np.array([[0., 0., 0.], [1., 0., 0.], [3., 0., 0.]])
oxygen = sorted({i for match in chematic.smarts_find('[O]', mol) for i in match})
carbon = sorted({i for match in chematic.smarts_find('[C]', mol) for i in match})
near_carbon = chematic.select_within(xyz, oxygen, carbon, cutoff=1.1)  # [0]
contacts = chematic.spatial_contacts(xyz, oxygen, carbon, cutoff=2.0)
nearest = chematic.nearest_atoms(xyz, oxygen, carbon)
```

The cutoff is inclusive. `spatial_contacts` returns sorted
`(reference, candidate, distance)` tuples; `select_within` returns sorted,
unique candidate indices. `nearest_atoms` returns `(candidate, distance)` or
`None` for each reference in reference order, choosing the smallest index on a
distance tie. Same-index pairs are excluded unless `include_self=True`.

The Python limits are 100,000 points, 10 million candidate comparisons and
one million intermediate/output edges, adjustable downward. Radius search
builds a graph on the union of both selections, so intermediate pairs not in
the final result also count towards its limits. Nearest search is exhaustive
and bounded. Invalid coordinates and limits raise `ValueError`; duplicates or
out-of-range indices are rejected. No periodic images are considered.

For a periodic structure, the existing `PeriodicStructure.neighbors(cutoff)`
returns directed periodic neighbor records with `center_index`,
`neighbor_index`, `image`, `displacement` and `distance`. Filter those
records by selected index sets, retaining `image` to distinguish periodic
copies. Unlike the non-periodic functions, nonzero images of the same site can
be valid neighbors.
