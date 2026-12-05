# Harmonic distance restraints in 4D

RDKit's all-in-one ETKDG force field uses flat-bottom harmonic distance
restraints for topological 1–2 and 1–3 pairs. In the
[2026.09.3 source](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/ForceField/DistanceConstraints.cpp),
the aggregate restraint computes distance using all coordinate dimensions,
but updates only three gradient components. We reproduced that behavior in
the published macOS arm64 wheel. This is a term-level observation; its effect
on complete embeddings and other RDKit versions or platforms is not measured.

The standalone Rust `HarmonicDistanceField` supplies two explicit modes:

- `RdkitCompatible` evaluates the same energy and leaves the fourth gradient
  component zero in 4D, matching the observed reference behavior.
- `AllDimensions` also updates the fourth component. For nonzero distances
  of at least `1e-8`, this is the derivative of the same energy in all
  dimensions; the existing RDKit small-distance denominator clamp is retained.

Both modes agree in 3D. Bounds, constants, atom indices, dimensions and
coordinates are validated; invalid or non-finite inputs return errors instead
of partial results. The new primitive is **not integrated into existing
embedding** and does not implement all-in-one ETKDGv4.

## Verification

The wheel fixture has 67 synthetic cases: 33 in 3D and 34 in 4D, including
one with separation solely in the fourth coordinate. Rust's compatible
energy and gradient match the pinned wheel within 1e-10 in all cases. The
`AllDimensions` gradient matches central finite differences within 1e-6 on
these nondegenerate inputs; the two modes are identical in every 3D case.

For the fourth-only example, points `(0,0,0,0)` and `(0,0,0,2)` have an
upper bound of 1 and force constant 10. The wheel reports energy 5 and zero
gradients in both fourth components, while finite differences give about
`(-10, +10)`. The opt-in all-dimensions mode returns exactly those values.
This does not prove that using it improves embedding quality or fixed-seed
parity, and no such change is made here.

The fixture SHA-256 is
`b49d0221e170b8b67c5455cc3542fc31a4058ea38926febe2ba6d288b61d3ae1`.
Reference: RDKit 2026.09.3 macOS arm64 CPython 3.12 wheel SHA-256
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`;
the ForceField library SHA-256 is
`9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398`.
Host: macOS 27.0.1 arm64, CPython 3.12.13 and Rust 1.100.0.

## Reproduce

The [oracle](wheel-oracle.py) uses private C++ object layouts and raw pointers,
and deliberately skips destructors. It checks platform, RDKit version and
library hash, but must run in an isolated disposable process. With the pinned
wheel and NumPy:

```sh
python benchmarks/2026-12-06-etkdg-v4-harmonic-gradient/wheel-oracle.py /tmp/harmonic.json
cargo test -p chematic-3d --lib rdkit_embed::harmonic_distance
```

Compare the output to the committed
[fixture](../../crates/chematic-3d/src/rdkit_embed/harmonic_distance/rdkit_wheel_fixture.json).
The oracle script SHA-256 is
`00e1e2ec149408ebfc970da17665add3fe3c4556aaa4fdc422f5df79c4d61047`.
