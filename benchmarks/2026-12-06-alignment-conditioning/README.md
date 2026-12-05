# Near-degenerate rigid alignment

The existing Kabsch fit diagonalized the squared covariance matrix. For a
nearly planar cloud, the smallest singular value could be inaccurate but still
positive; dividing by it produced a non-orthogonal transform. The eight-point
regression in `align::tests::nearly_planar_alignment_remains_a_rigid_rotation`
contains two clouds related by a rigid rotation and translation. The old
source produced RMSD 0.000874437 Å and distorted a pairwise distance by up to
0.00002435 Å. NumPy's SVD found approximately zero RMSD. A returned rotation
must preserve all distances, regardless of the RMSD threshold a caller uses.

The replacement solves the scaled symmetric quaternion eigenproblem for the
least-squares **proper** rotation, avoiding the squared condition number.
Reflections remain forbidden. Zero covariance retains the identity rotation.
Regression tests cover near-planar and near-linear clouds, small coordinate
scales, reflections, exact planar/linear cases, and transformation of points
outside the fit. The public API and coordinate correspondence do not change.

## Development comparisons

On macOS 27.0.1 arm64, CPython 3.13.6, NumPy 2.5.3 and a Rust debug source
build, [`compare_numpy.py`](compare_numpy.py) generated 18,000 seeded pairs of
synthetic eight-point clouds. These include exact and near-planar rigid copies,
near-linear and small-scale rigid copies, independent shapes and reflections.
The maximum absolute RMSD difference against an independent NumPy SVD proper
fit was 6.49e-11 Å; no case exceeded 1e-6 Å. The maximum pairwise-distance
distortion under the reported transform was 1.43e-14 Å. Results, seeds and
extension/script hashes are in [`result.json`](result.json). This is not a
claim about arbitrary inputs or physical conformer accuracy.

A second comparison used only the 138 previously exposed PoseBusters cases from
[#1612](https://github.com/kent-tokyo/chematic/pull/1612). Across 719 available
atom-ordered seed pairs, the largest difference from NumPy was 3.78e-15 Å
([`exposed.json`](exposed.json)). This checks fitting the saved coordinates;
it does not evaluate generated-pose quality or symmetry-aware atom matching.
The 118 unverified PoseBusters cases were not accessed.

There is a speed tradeoff. On one nearly planar eight-point pair, five
alternating optimized standalone Rust runs of 200,000 fits each had median
**362 ns before versus 587 ns after** (approximately 62% slower). Both include
allocation inside the alignment function. The first pair of timings was
slower for both builds; raw values and source hashes are in
[`timing.json`](timing.json). This microbenchmark is not an end-to-end
conformer-generation or search measurement; performance on other sizes and
platforms remains unmeasured.

## Reproduce

Build the current source Python extension, install NumPy, and run:

```sh
python benchmarks/2026-12-06-alignment-conditioning/compare_numpy.py --output /tmp/alignment.json
python benchmarks/2026-12-06-alignment-conditioning/compare_exposed.py --candidate /tmp/candidate.jsonl --output /tmp/alignment-exposed.json
python benchmarks/2026-12-06-alignment-conditioning/compare_speed.py --baseline 3e3095a3f5e1dac80a232dc0483c1ea7e3de9cfc --output /tmp/alignment-speed.json
```

The exposed comparison requires the uncompressed candidate archive from
#1612; its exact SHA-256 is checked. Each speed arm is a standalone `rustc -O`
compilation of its corresponding source with the same compiler and harness.
