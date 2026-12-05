# ETKDGv4 aggregated planarity terms

This adds a Rust `PlanarityField` that collects ordered out-of-plane terms and
returns the total energy and Cartesian derivatives for flat 3D or 4D inputs.
The fourth coordinate has zero derivative. It can expand an already identified
improper center into the three terms used by RDKit's all-in-one force field,
or consume the existing `CrystalFfDetails` improper-atom list. The published
RDKit 2026.09.3 all-in-one Gaussian planarity force constant, 0.001, is exposed
as a constant. Term order is preserved.

This is a continuation of the [single-term primitive](../2026-12-06-etkdg-v4-planarity/README.md).
The field does not discover centers by itself and adds no distance, chiral,
angle or Gaussian torsion forces. It is **not** an all-in-one ETKDGv4
implementation and does not change existing embeddings. Invalid indices,
repeated atoms, invalid constants, non-finite coordinates and degenerate
planes return errors without a partial result. Near singular geometries retain
RDKit's gradient clamps; the numerical derivative need not match there.

## Verification

The [recorded fixture](../../crates/chematic-3d/src/rdkit_embed/planarity_field/rdkit_wheel_fixture.json)
contains four synthetic nondegenerate geometries, each evaluated in 3D and 4D,
with two overlapping improper centers expanded into six ordered terms. All
8 aggregate energies and all gradient components agree with the pinned RDKit
2026.09.3 macOS arm64 wheel within 1e-9. The wheel harness also checks its
analytic gradients by central finite differences. Rust tests cover aggregate
finite differences, translational invariance, conversion from `CrystalFfDetails`,
4D zero derivatives, empty fields, malformed terms, bad dimensions and
non-finite/degenerate inputs. The sample tests term aggregation, not molecular
coverage, the complete force field, or experimental conformer quality.

The fixture SHA-256 is
`f701c0445d49fb57fc5d6a678f28592f51836445c7773371af567a6ccf17207c`.
The wheel SHA-256 is
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`;
the wheel's ForceFieldHelpers library SHA-256 is
`a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53`.
Host: macOS 27.0.1 arm64, CPython 3.12.13 and Rust 1.100.0.

## Reproduce

The wheel script uses private C++ layouts and raw pointers, and intentionally
skips C++ destructors. It checks the wheel library hash and platform but must
run as an isolated disposable process. With the pinned wheel and NumPy:

```sh
python benchmarks/2026-12-06-etkdg-v4-planarity-field/wheel-oracle.py /tmp/planarity-field.json
cargo test -p chematic-3d --lib rdkit_embed::planarity
```

The script reads the prior single-term fixture for coordinates. Compare its
output with the committed aggregate fixture. Its SHA-256 is
`8077dce9c192b4132ab21f1169002ade13f7637db98ef8d6d4eb393d4785c06b`.
