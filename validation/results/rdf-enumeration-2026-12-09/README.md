# Periodic RDF enumeration check

A CPython 3.13 macOS arm64 development wheel built from
`6da253b5063c10e55a2253065bdce71a99abeb09` was checked with NumPy 2.5.3.
One hundred deterministic cases each contain five frames with varying skewed
cells, alternating handedness, and coordinates shifted by lattice vectors and
common translations. Cell-axis scales are 8–14 Å; the cutoff is 3 Å.

The reference and target sets overlap in two atoms, leaving 18 ordered
non-self pairs per frame. A separate NumPy implementation computes the
shortest distance by enumerating 1,331 periodic images per pair, counts the
half-open distance bins, and evaluates shell-volume normalization with the
actual cell volume of each frame. A reciprocal-vector lower bound checks that
no excluded image can improve the minimum within the comparison tolerance.
The reference separately computes cumulative coordination.

All 500 frames passed: 799 in-cutoff directed pairs were counted. Bin edges,
counts, cumulative coordination and frame counts matched; the maximum absolute
RDF difference was `1.4210854715202004e-14`. This is a check of the formula
and the fixed synthetic inputs, not evidence that an arbitrary real system is
homogeneous, that all cell shapes are supported, or that each boundary/tie
case has been covered. Numerical output can vary with platform and toolchain.

Wheel SHA-256:
`d115ae6aca4a5c7de5bf801ef4bd03ef87392e178e2d31c8935ac87dd524f768`.
Loaded native extension SHA-256:
`fbaf6ea30f98327f84bb7a1eed7bb2df70676027319085dfcb108c03734e917d`.
The script verifies that the loaded native extension matches the given wheel.

```sh
PYTHONPATH=/path/to/installed/wheel python3 \
  scripts/validation/check_periodic_rdf_enumeration.py \
  --wheel /path/to/chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl
```
