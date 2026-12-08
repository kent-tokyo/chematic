# chematic-surface

`GridSampler` interpolates in Cartesian coordinates, including skewed grids.
Coordinates and mesh vertices use the input grid's units. `isosurface` uses
the classic marching-cubes table and deduplicates edge vertices. Grid values
equal to the level and alternating face signs return `AmbiguousCell`. The
classic table does not resolve all interior ambiguities and no general
topological correctness guarantee is made. The triangle limit bounds output.

For grids containing equal values or alternating faces, the explicit
`isosurface_tetrahedral` alternative subdivides each cube consistently and
interpolates a piecewise-linear field. It can produce a different surface from
trilinear marching cubes. Values exactly at the level belong to the high side,
and degenerate triangles are omitted. No universal topology guarantee is made.

Mesh normals follow triangle winding. Signed volume checks directed edge
incidence, not self-intersection, vertex manifoldness or shell nesting.
OBJ and ASCII PLY writers validate geometry before writing; I/O failures may
leave partial output. Table provenance and license are in
`../../THIRD_PARTY_NOTICES.md` and `SCIKIT-IMAGE-LICENSE`.
