# ETKDGv4 planarity energy and gradient

RDKit's all-in-one ETKDGv4 adds a planarity contribution that is distinct
from the older sequential ETDG inversion term. This change supplies a
standalone Rust four-atom energy and Cartesian-gradient primitive as one
building block. It does **not** implement the all-in-one force field,
minimization, or the ETKDGv4 preset, and does not change existing embeddings.

The formula and gradient follow RDKit 2026.09.3's
[`PlanarityContribs.cpp`](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/GraphMol/ForceFieldHelpers/CrystalFF/PlanarityContribs.cpp).
The point at index 1 is the central atom; the penalty is `0.5 * k * chi²`,
where `chi` is an out-of-plane angle in degrees. The Rust API takes XYZ
coordinates; RDKit's fourth coordinate does not affect this term. Negative or
non-finite force constants, non-finite coordinates, coincident vectors, and
undefined or near-degenerate planes return explicit errors. RDKit's gradient
clamps near angular singularities are retained, so finite-difference equality
is not asserted in that region.

## Verification

The committed [fixture](../../crates/chematic-3d/src/rdkit_embed/planarity/rdkit_wheel_fixture.json)
contains 44 synthetic nondegenerate XYZ geometries, each evaluated in 3D and
4D, with four force constants. Its SHA-256 is
`2dd02530b65a6491d950a0c8c675230ddd06b18c995c929cd179d43f5d139547`.
On all 88 cases, the Rust energy and each XYZ gradient component match the
pinned RDKit wheel within 1e-9; all reference fourth gradient components are
zero. The wheel-side harness independently checks all gradient components by
central finite differences on these nonsingular cases. Rust tests also check
finite differences, translation invariance and invalid/degenerate inputs.
These synthetic points do not establish general molecule or embedding parity.

The oracle used RDKit 2026.09.3's macOS arm64 CPython 3.12 wheel, SHA-256
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.
Its ForceFieldHelpers library SHA-256 is
`a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53`.
The test host was macOS 27.0.1 arm64, CPython 3.12.13 and Rust 1.100.0.

## Reproduce

`wheel-oracle.py` constructs private C++ objects and overwrites their vector
fields via `ctypes`; it verifies platform, RDKit version and library hash but
is an unsupported ABI probe and must run in an isolated disposable process.
With the pinned wheel and NumPy installed, run:

```sh
python benchmarks/2026-12-06-etkdg-v4-planarity/wheel-oracle.py /tmp/planarity-fixture.json
cargo test -p chematic-3d --lib rdkit_embed::planarity
```

The generated fixture can be compared with the committed JSON. The oracle
script SHA-256 is `ba86829dc444fbdabcb0d30fb6887b43ec0414767d08b659a285fdb2ab524bb7`.
The 4D calls exercise the same XYZ values with nonzero fourth coordinates;
the public Rust primitive evaluates only XYZ, so this is a term-level check,
not a 4D embedding comparison.
