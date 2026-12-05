# Four-dimensional distance-field diagnostic

This experiment compares **only the distance-violation contribution**, not a
complete ETKDG embedding or physical conformer quality. Chirality,
fourth-dimension penalty, experimental torsions and basic knowledge are not
included. Same-input agreement here does not locate the first divergence in a
real embedding or justify changing arithmetic in production. The [earlier
3D experiment](../2026-12-04-etkdg-fma-probe/same-input/README.md) found
that matching this term did not establish an end-to-end improvement.

The macOS arm64 RDKit 2026.09.3 wheel (CPython 3.12, SHA-256
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`)
is compared with chematic source `d5cf4fcf2550525851d701e6d41d76c77f9451df`
(PR #1495, debug test build). Host: macOS 27.0.1 arm64, Rust 1.100.0,
CPython 3.12.13 and NumPy 2.3.5. The checked inputs are archived in
`inputs.jsonl.gz` (SHA-256
`c3dd37237ac745f2ab3f2ec0693f4d5ed455cbae35a1e79ef6eaba6c254a48bc`).

The first 245 cases use the existing exposed 3D distance-only sample; their
first three coordinates and bounds are from the prior identical-input probe.
The final two cases are exposed macrocycle follow-up indices 8 and 339:
the first three coordinates are RDKit `onlyInitialEmbedding` results, and
bounds are RDKit smoothed macrocycle bounds. These 3D coordinates are from
independent embedding calls, not captured complete 4D trajectories. For every
case the fourth coordinate is synthetic: `1.5 * sin(1.13 * (atom_index + 1)
+ case_index)`, where case_index is 0–244 for the first group and the original
macrocycle index for the last two. These inputs exercise 4D arithmetic; they
are not representative samples of RDKit's actual fourth coordinates.

## Energy and gradient

On identical coordinates and bounds, a standalone Rust calculation is checked
against the wheel's private distance contribution. Mode 0 is the unfused
calculation, mode 1 fuses the squared-distance accumulation, mode 2 fuses
energy accumulation, and mode 3 fuses both. The unfused standalone output
matched the actual chematic `DgField` energy and every gradient component on
all 247 inputs. The following counts are exact equality, not a quality metric.

| Mode | Exact energy | Exact full gradient |
|---|---:|---:|
| Unfused | 126/247 | 0/247 |
| Fused squared distance | 170/247 | 247/247 |
| Fused energy | 159/247 | 0/247 |
| Both fused | 247/247 | 247/247 |

Maximum absolute unfused differences were 5.82e-11 in energy and 1.46e-11 in
a gradient component. The two fused operations matching this dataset does not
establish bit identity across other inputs, toolchains or platforms.

## Minimization

Both implementations start from the exact same stored 4D coordinates and
bounds, with a basin threshold of 5, force tolerance 0.001 and a distance-only
field. Each iteration limit is a separate restart, and the values below are
maximum absolute differences over the four coordinates, not aligned RMSD.

| Limit | Cases | Within 1e-8 | Same status | Largest difference |
|---:|---:|---:|---:|---:|
| 1 | 247 | 247 | 247 | 5.77e-15 |
| 2 | 247 | 247 | 247 | 1.72e-13 |
| 3 | 247 | 247 | 247 | 1.97e-11 |
| 5 | 247 | 247 | 247 | 2.45e-11 |
| 10 | 247 | 247 | 247 | 7.42e-11 |
| 25 | 12 | 11 | 12 | 1.18e-8 |
| 50 | 12 | 10 | 12 | 1.57e-6 |
| 100 | 12 | 2 | 12 | 4.85e-5 |
| 200 | 12 | 1 | 12 | 7.66e-5 |

The 12 longer cases were selected **after** measuring the first 247: the ten
largest differences at iteration 10, plus both macrocycles. Their later
results are therefore deliberately biased toward divergence. These are
separate capped minimizations; matching status does not prove convergence or
physical validity. Small initial differences and subsequent growth are
observed together; the experiment does not prove which operation caused the
later differences.

## Reproduce

The wheel scripts use private C++ ABI layouts, raw pointers and a fabricated
vtable. They are experimental, not supported RDKit APIs: use a disposable child
process and the exact pinned macOS wheel. They reject other platforms, RDKit
versions and library hashes. The diagnostic Rust patch is **not** a library
change; apply it only in a disposable clean checkout of the source commit.

```sh
python3 benchmarks/2026-12-06-etkdg-4d-distance/check.py
python3 benchmarks/2026-12-06-etkdg-4d-distance/prepare.py /tmp/dg4
# Run with the pinned RDKit/NumPy environment:
python benchmarks/2026-12-06-etkdg-4d-distance/wheel-energy-gradient.py /tmp/dg4/all.jsonl /tmp/dg4/energy.json
python benchmarks/2026-12-06-etkdg-4d-distance/wheel-iterations.py /tmp/dg4/all.jsonl /tmp/dg4/wheel.json
python benchmarks/2026-12-06-etkdg-4d-distance/wheel-selected.py /tmp/dg4/selected.jsonl /tmp/dg4/wheel-selected.json
rustc -C opt-level=3 benchmarks/2026-12-06-etkdg-4d-distance/distance-reference.rs -o /tmp/dg4/reference
/tmp/dg4/reference 0 < /tmp/dg4/all.txt > /tmp/dg4/reference-0.txt
# Repeat for modes 1, 2 and 3. Then in a disposable checkout:
git apply benchmarks/2026-12-06-etkdg-4d-distance/production-diagnostic.patch
DG4_INPUT=/tmp/dg4/all.txt DG4_OUTPUT=/tmp/dg4/production-energy.txt DG4_ITERATIONS=0 cargo test -p chematic-3d --lib temporary_dg4_experiment
DG4_INPUT=/tmp/dg4/all.txt DG4_OUTPUT=/tmp/dg4/production.txt DG4_ITERATIONS=1,2,3,5,10 cargo test -p chematic-3d --lib temporary_dg4_experiment
DG4_INPUT=/tmp/dg4/selected.txt DG4_OUTPUT=/tmp/dg4/production-selected.txt DG4_ITERATIONS=10,25,50,100,200 cargo test -p chematic-3d --lib temporary_dg4_experiment
```

The archived raw outputs are checked by `check.py`. The parameterized patch
was separately applied and its selected-case outputs reproduced byte for byte.
