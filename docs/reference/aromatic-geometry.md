# Aromatic-ring geometry

`aromatic_ring_geometries(mol, coordinates, planarity_tolerance)` finds rings
using chematic's current aromatic-ring model and returns atom indices, centroid,
normal and maximum deviation from the selected plane. Coordinates are a
float64 `(N, 3)` NumPy array in molecule atom order. Ring membership can depend
on the aromaticity model and fused-ring decomposition.

The plane normal comes from the largest cross product of centroid-relative atom
vectors. It is not a least-squares plane, and its sign is arbitrary. The
caller supplies an absolute planarity tolerance in coordinate units; degenerate
or more strongly nonplanar rings are rejected instead of being assigned an
arbitrary plane. Python accepts at most 4,096 atoms, 4,096 rings and 64 atoms
per ring. Coordinates are non-periodic; unwrap bonded rings before analysis.

`ring_stacking_geometry` takes two disjoint index lists in one coordinate array
and requires explicit maximum centroid distance, unoriented normal angle in
degrees, and lateral offset. It returns those thresholds alongside measured
centroid distance, normal angle and offsets relative to both planes. The
`parallel_candidate` flag is true when all specified thresholds pass. This is
a geometric filter, not an interaction energy or a proof of π–π stacking; it
does not classify edge-to-face configurations.
