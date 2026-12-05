# Molecular Gaussian torsion contribution

`GaussianTorsionField` aggregates Gaussian torsion energy and Cartesian gradients in molecule atom order. It can consume the ordered experimental terms from `match_v4_experimental_torsions` and applies a finite user-supplied scale to each term. Profiles with identical bitwise coefficients share an immutable lookup table. The constructor rejects out-of-range or repeated atom indices, invalid scales and invalid profiles; evaluation rejects mismatched or non-finite coordinates, undefined torsion geometry and non-finite sums without returning a partial result. An empty field returns zero energy and gradient for a correctly sized, finite coordinate set.

This field includes **only the Gaussian experimental torsion contribution**. It does not add basic-knowledge, distance, angle or improper terms and does not perform minimization or enable ETKDGv4 embedding. The interpolated derivative is independently interpolated and is not exactly the derivative of piecewise-linear interpolated energy. Physical forces are the negatives of the returned energy gradients.

## RDKit wheel comparison

Use the pinned RDKit 2026.09.3 macOS arm64 wheel, plain distance-geometry coordinates and experimental torsion matches selected by the preceding [pattern comparison](../2026-12-05-gaussian-torsion-patterns/README.md). From its two samples, select the first 10 molecules containing a regular term, first 10 containing a small-ring term and all 12 containing a macrocycle term; categories can overlap. For each selected molecule, generate coordinates using seeds 7 and 42, then evaluate all selected experimental terms with scaling 1.0 and 0.05. Both scales are applied to energy and gradient. This yields 64 coordinate sets and 128 wheel comparisons; all embeddings succeeded. The 64 fields contain 2–51 terms, and every field includes terms sharing atoms. These molecules were selected from previously inspected corpus slices; they are not a sealed holdout or experimental structures.

The Rust test independently matches the molecule's patterns, checks all returned terms against the wheel-derived inputs, and evaluates the complete Gaussian contribution at the same coordinates. On this host, the maximum absolute difference across all 128 comparisons was `3.13e-13` for energy and `7.02e-11` for a Cartesian gradient component. The test tolerance is `2e-9 * (1 + |reference|)`. A reflection test, caching check and typed-error tests cover additional behavior. Reference inputs, all molecular coordinates, terms and full gradients are retained in `crates/chematic-3d/tests/fixtures/gaussian-torsion-field/rdkit-2026.09.3-macos-arm64.json`.

The RDKit contribution is accessed through a hash-pinned private C++ ABI, with object-layout and duplicate-term/scaling preflight checks. It is not a supported or portable RDKit interface; the hash check covers the wheel library file, not all dependencies resolved by the dynamic loader. The comparison concerns selected Gaussian torsions only and does not establish general 3D accuracy, convergence, performance, other-platform parity or physical conformer quality.

## Reproduce

Compile the scalar shim as in the [scalar-kernel report](../2026-12-05-gaussian-torsion/README.md). Use the same extracted, hash-pinned RDKit wheel for compilation, Python imports and `DYLD_LIBRARY_PATH`; NumPy and both committed pattern-comparison datasets must also be available.

```sh
DYLD_LIBRARY_PATH="$RDKIT_SITE/rdkit/.dylibs" python scripts/validation/rdkit_gaussian_field_probe.py \
  --shim /tmp/rdkit_gaussian_shim.dylib --output /tmp/rdkit-gaussian-field.json
cargo test -p chematic-3d --lib gaussian_torsion_field::tests -- --nocapture
```

The probe's source, input hashes and wheel library hash are recorded in the fixture. Its private ABI and Python-owned C++ layout are intentionally used only in a disposable process. Source attribution is in `THIRD_PARTY_NOTICES.md`.
