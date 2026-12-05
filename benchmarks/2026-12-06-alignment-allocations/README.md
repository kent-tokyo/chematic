# Avoiding temporary allocations in 3D alignment

The quaternion fit added in [#1614](https://github.com/kent-tokyo/chematic/pull/1614)
allocated two centered coordinate arrays on each call. This change centers one
point at a time while accumulating the covariance and the final residual. It
retains the order of arithmetic within each accumulation and allocates no
coordinate arrays inside `align_coords`. The public API and fitting algorithm
are unchanged.

## Development measurement

On macOS 27.0.1 arm64 with `rustc 1.100.0 -O`, a standalone harness compiled
parent `3301ff16b66cfceedf8a82f79ad86ae8630c1554` and the candidate source
with the same compiler. Across 10,000 deterministic finite synthetic cases,
including empty inputs, unequal lengths, near-planar shapes, reflections and
perturbed points, every returned rotation component, translation component and
RMSD matched bit for bit. This checks the stated cases on this compiler and
architecture, not all floating-point inputs or platforms.

The table shows nanoseconds per fit, median of five alternating runs. Each
point count uses one rigidly transformed synthetic cloud and the same pair for
all iterations. Raw timings, hashes and compiler identity are in
[`result.json`](result.json).

| Points | Parent ns/fit | Candidate ns/fit |
| ---: | ---: | ---: |
| 8 | 689.502 | 657.408 |
| 32 | 772.048 | 734.437 |
| 128 | 1079.370 | 1039.788 |
| 512 | 2524.411 | 2376.786 |

These microbenchmarks do not measure molecular embedding, symmetry matching,
or end-to-end search. They do not eliminate the speed regression reported in
[#1614](https://github.com/kent-tokyo/chematic/pull/1614) against the older,
numerically unstable alignment implementation.

## Reproduce

```sh
python3 benchmarks/2026-12-06-alignment-allocations/compare.py \
  --baseline 3301ff16b66cfceedf8a82f79ad86ae8630c1554 --output /tmp/alignment-allocations.json
```

The script builds a temporary executable containing both implementations,
checks bitwise results, and times each arm in alternating order. The working
tree supplies the candidate source. The parent commit must be available in the
local Git object database; the script does not fetch or change any branch.

The parent NumPy comparison was also rerun against the candidate source Python
extension. All ten aggregate groups matched the parent report exactly;
[`numpy.json`](numpy.json) records the new extension hash. The check covers
18,000 synthetic fits on this host and includes proper-rotation reflections,
near-degenerate and small-scale inputs. See the [parent report](../2026-12-06-alignment-conditioning/README.md)
for its method and limitations.
