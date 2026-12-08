# Periodic radial distribution

`RdfAccumulator` consumes frames one at a time. Two nonempty selections refer
to fixed atom indices. For every frame it counts ordered A-to-B pairs under
the minimum-image convention, excluding pairs where the indices coincide.
Selections may overlap; duplicate indices within either selection are rejected.
The number of pairs per frame is capped at construction.

For bin `[r_i, r_(i+1))`, `g(r)` is the count divided by the sum over frames
of `P * shell_volume / cell_volume`, where P is the number of non-self ordered
pairs. This supports changing cell volume. `coordination` is the cumulative
pair count divided by frame count and the number of A atoms. This conventional
normalization assumes a homogeneous fully periodic 3D system; selections and
finite-size effects may make it unsuitable for a particular analysis.

For triclinic cells the cutoff must not exceed half the minimum cell height.
This conservative restriction ensures the complete spherical shell lies within
the minimum-image domain. The input is in Å, and the cutoff itself is excluded.
Rejected frames leave the accumulator unchanged. The result provides raw
counts, bin edges, RDF, coordination and frame count; it does not estimate
statistical uncertainty.
