# Checking ambiguous DCD cells

DCD writers use several interpretations of the six unit-cell values. The
`unambiguous` convention tries cosine angles, degree angles and the CHARMM
symmetric shape matrix. If all numerically valid interpretations give the
same cell metric, it returns a cell; if two valid interpretations give
different metrics, it returns `ambiguous cell convention`. When no
interpretation is valid, it returns a cell-geometry error. A missing cell
record or six zero values remain `None`.

The metric is the Gram matrix of the three cell vectors, so rotations of the
whole cell do not cause a false conflict. Corresponding components are
considered equal when their absolute difference is at most
`1e-10 * max(1, |a|, |b|)` in Å². Non-finite metrics are rejected. This is a
conservative ambiguity check, not proof of which encoding a producer used or
of physical correctness. It may reject files whose producer convention is
known; in that case, select `cosines`, `degrees` or `charmm-matrix` explicitly.
If several interpretations happen to have equivalent metrics, source format
identity remains unknown.

```python
import chematic

frames = chematic.read_trajectory(data, "dcd", dcd_cell_angles="unambiguous")
with chematic.TrajectoryReader("simulation.dcd", dcd_cell_angles="unambiguous") as reader:
    for frame in reader:
        print(frame["positions"])
```

The same string works in `read_trajectory_json`, `TrajectoryChunkReader`, and
`read_trajectory_frame` in WebAssembly. Rust callers use
`DcdCellConvention::Unambiguous` with `cell_matrix_with`,
`read_frames_with_convention` or the streaming readers. Existing defaults and
the `auto` heuristic are unchanged; `auto` can choose the wrong interpretation
for ambiguous values.

The `chemfiles-charmm-matrix.dcd` fixture demonstrates the distinction: the
heuristic and `charmm-matrix` return different metrics, and `unambiguous`
rejects it. The fixture and its CC0 source are identified in
[`chemfiles-fixtures.md`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-trajectory/tests/fixtures/chemfiles-fixtures.md).
