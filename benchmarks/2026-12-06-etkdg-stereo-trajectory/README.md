# Two macrocycle first-minimization diagnostics

The published macOS wheels disagreed on first-attempt acceptance for two
exposed macrocycles, indices 8 and 339, in the follow-up described in PR #1495.
The [distance-only synthetic 4D experiment](../2026-12-06-etkdg-4d-distance/README.md)
did not include their real source-generated fourth coordinates or chiral
constraints. Here we use chematic's actual initial 4D coordinates, smoothed
bounds and chiral sets, then compare the first distance-geometry field using
exactly the same serialized inputs.

This is a **wheel-assisted diagnostic**, not a reconstruction of RDKit's
complete embedding. RDKit's actual initial fourth coordinates and internally
generated chiral set were not observed. The distance and chiral terms and
minimizer come from the pinned RDKit wheel; the fourth-coordinate penalty is
a Python callback reproducing the formula in RDKit's public
[`FourthDimContribs.h`](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/DistGeom/FourthDimContribs.h),
not compiled code from the wheel. Its arithmetic may differ from the wheel's
inlined implementation. The experiment does not identify the first divergent
operation, establish which implementation is correct, or measure geometry
quality. It does not include the later 4D-to-3D minimization, experimental
torsions, basic knowledge or stereo acceptance checks.

## Setup and results

The source state comes from chematic `d5cf4fcf2550525851d701e6d41d76c77f9451df`
(the production code in #1495 and #1587 is identical for this experiment),
a debug Rust test build, seed 42, basin threshold 5, chiral weight 1,
fourth-dimension weight 0.1 and force tolerance 0.001. Initial coordinates are
from its first random-distance metric embedding; no minimization has occurred.
The two cases have 71 and 135 explicit-hydrogen atoms and 7 and 14 source
chiral sets. On the public RDKit API, their seed-42 first-attempt XYZ initial
coordinates differ from the source XYZ by at most 3.56e-15 and 1.50e-14;
smoothed bounds differ by at most 3.56e-15 and 7.11e-15. This does not
validate RDKit's hidden fourth coordinates or chiral-set generation.

The wheel is RDKit 2026.09.3 for CPython 3.12 on macOS arm64 (SHA-256
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`);
its three dependent library hashes are checked by the harness. Host: macOS
27.0.1 arm64, CPython 3.12.13, NumPy 2.3.5, Rust 1.100.0. At the exact same
source-generated inputs, source and wheel-assisted initial energies differed
by 4.55e-13 and 0; maximum gradient-component differences were 5.69e-14 and
3.64e-12 respectively.

For each limit the minimizations restart independently from those exact
inputs. The table reports maximum absolute coordinate difference across all
four dimensions. Status agrees in every row: `0` converged, `1` did not
confirm convergence within the limit.

| Limit | Case 8 difference | Status | Case 339 difference | Status |
|---:|---:|---:|---:|---:|
| 1 | 8.89e-16 | 1 | 1.78e-15 | 1 |
| 2 | 1.34e-15 | 1 | 6.22e-15 | 1 |
| 10 | 9.33e-15 | 1 | 3.56e-12 | 1 |
| 100 | 6.21e-7 | 1 | 0.01382 | 1 |
| 400 | 0.60682 | 0 | 0.04679 | 1 |

A very small initial field difference and later trajectory divergence are
observed on two selected cases; this association does not prove causality.
A `1` status means the real embedding's loop would continue, so the capped
400-step output for case 339 is not its completed first minimization.

## Reproduce

The wheel harness uses private C++ ABIs, raw pointers and fabricated vtables.
It verifies the platform and library hashes and checks its fourth-term
callbacks, but must still run in an isolated disposable child process. The
source patch is diagnostic only; apply it in a disposable clean checkout of
the stated source, never as a production change. These commands assume a
separate pinned RDKit/NumPy Python environment for the wheel scripts.

```sh
python3 benchmarks/2026-12-06-etkdg-stereo-trajectory/check.py
python benchmarks/2026-12-06-etkdg-stereo-trajectory/rdkit-initial.py /tmp/macro-rdkit-initial.json
git apply benchmarks/2026-12-06-etkdg-stereo-trajectory/source-diagnostic.patch
MACRO4_CASES="$PWD/benchmarks/2026-12-06-etkdg-stereo-trajectory/cases.json" MACRO4_STATE=/tmp/macro-source.json cargo test -p chematic-3d --lib temporary_macro4_actual_initial
MACRO4_STATE=/tmp/macro-source.json MACRO4_OUTPUT=/tmp/macro-source-iterations.json cargo test -p chematic-3d --lib temporary_macro4_fullfield_iterations
python benchmarks/2026-12-06-etkdg-stereo-trajectory/wheel-experiment.py /tmp/macro-source.json /tmp/macro-wheel-iterations.json
```

Both source outputs and the wheel-assisted outputs reproduced byte for byte on
the same host. The archived raw data, public initial-state witness and
`check.py` retain the limits and differences above. Neither these two cases
nor this host establish a population rate or cross-platform behavior.
