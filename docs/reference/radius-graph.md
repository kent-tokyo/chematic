# Non-periodic radius graphs

`chematic.radius_graph` constructs directed neighbor edges from Cartesian
coordinates. It is useful as geometric input to a graph-learning pipeline;
it does not compute atomic features, train a model, or infer bonds.

```python
import numpy as np
import chematic

coords = np.array([[0., 0., 0.], [1., 0., 0.], [3., 0., 0.]], dtype=np.float64)
graph = chematic.radius_graph(coords, cutoff=1.5)
# graph["edge_index"]: int64, shape (2, E), source row then target row
# graph["displacement"]: float64, shape (E, 3), target minus source
# graph["distance"]: float64, shape (E,)
```

Cutoff and coordinates must use the same units. A pair at the cutoff is
included, both directions are returned, coincident distinct points are
included, and self loops are omitted. Edges are sorted by source and target.
The Python function accepts a two-dimensional `float64` NumPy array, including
non-contiguous arrays. Invalid or non-finite input and exceeded limits raise
`ValueError`, with no partial graph. At most 100,000 points, 10 million
candidate pair comparisons and 1 million directed edges are permitted;
`max_candidate_pairs` and `max_edges` can lower those limits.

Coordinates whose magnitude divided by cutoff exceeds 2^45 are rejected to
keep spatial indexing numerically bounded. This API is non-periodic; for a
periodic crystal, use the periodic neighbor APIs in `chematic-crystal`.
