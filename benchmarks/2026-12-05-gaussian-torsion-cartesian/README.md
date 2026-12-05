# Gaussian torsion Cartesian gradients

The scalar Gaussian table evaluates one four-atom geometry and returns its energy and Cartesian energy gradient. A physical force is the negative of that gradient. The calculation uses the existing RDKit-compatible torsion geometry and gradient helpers. Subsequent work [aggregates experimental Gaussian terms](../2026-12-05-gaussian-torsion-field/README.md), but does not assemble the complete molecular force field or run a minimizer. Non-finite coordinates and coincident or collinear geometries produce typed errors, rather than certifying a zero gradient for an undefined torsion. RDKit's private contribution has different degenerate-geometry behavior, so this is an intentional boundary.

RDKit interpolates energy and angular-gradient tables independently. Consequently the returned Cartesian gradient approximates the derivative of the underlying continuous profile and is not exactly the mathematical derivative of the piecewise-linear interpolated energy. This behavior matters when choosing an optimizer and interpreting finite differences; matching RDKit's individual contribution does not prove convergence or physical conformer quality.

## Verification

The pinned RDKit 2026.09.3 macOS arm64 wheel evaluated individual Gaussian contributions on identical input coordinates. From the two previously used pattern-comparison samples, the first 20 molecules with a regular term, first 20 with a small-ring term and all 12 with a macrocycle term were selected; categories may overlap. For each selected molecule, one term was evaluated at conformers generated with plain distance geometry at seeds 7, 42 and 99. All 156 RDKit embeddings succeeded. These are selected torsion terms and coordinates, not independent molecular or experimental test sets.

For those 156 cases, the maximum absolute difference was `1.78e-14` in energy and `1.95e-13` in any Cartesian gradient component on this host. Eight additional synthetic torsions include angles at and near 0 and pi to exercise the reference's small-sine guard. Across all 164 cases the maximum component gradient difference was `7.15e-13`. Tests use the portable tolerance `2e-10 * (1 + |reference|)`. The fixture records each selected input, term, coordinates, energy and gradient. Additional tests check translation and reflection behavior, compare with finite differences of the continuous Gaussian energy within the interpolation tolerance, and reject coincident, collinear and non-finite coordinates.

The wheel probe calls non-public C++ ABI using constructed object layouts and pointer-backed arrays in a disposable process; it is neither a supported RDKit API nor portable to other architectures. It checks the expected wheel library SHA-256 (`a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53`), object sizes and an orthogonal-energy/finite-difference preflight. The hash guard checks the supplied wheel file, not every dependency that the dynamic loader resolves. The data source hashes and the per-case outcomes are in `crates/chematic-3d/tests/fixtures/gaussian-torsion-cartesian/rdkit-2026.09.3-macos-arm64.json`. This does not establish parity on other systems, all molecules, full molecular forces, speed or ETKDGv4 conformers.

## Reproduce

Compile the scalar shim as described in the [scalar-kernel report](../2026-12-05-gaussian-torsion/README.md), using the same extracted and hash-pinned RDKit wheel for compilation, Python imports and `DYLD_LIBRARY_PATH`. With that wheel, NumPy, and the two committed [pattern-comparison inputs](../2026-12-05-gaussian-torsion-patterns/README.md) available:

```sh
DYLD_LIBRARY_PATH="$RDKIT_SITE/rdkit/.dylibs" python scripts/validation/rdkit_gaussian_cartesian_probe.py \
  --shim /tmp/rdkit_gaussian_shim.dylib --output /tmp/gaussian-cartesian.json
cargo test -p chematic-3d --lib gaussian_torsion::cartesian_tests -- --nocapture
```

The source implementation and derived fixture retain RDKit BSD attribution in `THIRD_PARTY_NOTICES.md`. The comparison script uses private ABI and must not be used with a different wheel merely because the filenames match.
