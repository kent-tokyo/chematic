# Gaussian torsion scalar kernel

RDKit 2026.09.3's ETversion 4 uses Gaussian-fit torsion profiles. This numerical component implements their scalar energy and angle derivative and a 180-point table with separately interpolated energy and derivative. Later work adds [experimental-pattern selection](../2026-12-05-gaussian-torsion-patterns/README.md) and [individual Cartesian gradients](../2026-12-05-gaussian-torsion-cartesian/README.md); it does not yet assemble the complete ETKDGv4 field, run the all-in-one minimizer, or enable ETKDGv4 embedding. RDKit's table interpolates the derivative separately, so the returned interpolated derivative is not generally the exact derivative of the piecewise-linear interpolated energy.

The equations, grid and parameter samples are derived from [RDKit 2026.09.3 CrystalFF](https://github.com/rdkit/rdkit/tree/2b54009e0b381fa12447402412dd0701d16f8138/Code/GraphMol/ForceFieldHelpers/CrystalFF); see `THIRD_PARTY_NOTICES.md`. Input validation rejects malformed profiles and results that cannot be represented. When direct accumulation underflows or overflows, chematic uses log-domain rescaling; this intentionally differs from RDKit's non-finite results in extreme cases.

## Verification

- Four representative profiles and eleven angles each include direct and interpolated energy/derivative values from the RDKit 2026.09.3 macOS arm64 wheel. Rust tests also compare the direct derivative to a central finite difference.
- All 365 regular, 101 small-ring and 367 macrocycle profiles from that release were tested at four angles each: 3,332 direct energy/derivative pairs and 3,332 interpolated pairs matched the wheel-derived values within `2e-12 * (1 + |reference|)`. The 180 grid entries of each profile were finite in both implementations. This is not an all-angle equality claim.
- Invalid peak parameters and non-finite or out-of-range angles return typed errors. In a synthetic single-peak test with height 1, position 0, width 0.001 radians and angle 1 radian, the pinned RDKit wheel returned energy `inf` and derivative `-0.0`; rescaling yields a finite energy and derivative, checked against finite differences. This extreme profile is not drawn from the 833 RDKit profiles and does not establish a practical conformer-quality improvement. A profile whose arithmetic remains unrepresentable returns an error. No 3D forces, stereochemical outcomes, physical accuracy, timing or other platform was tested by this scalar comparison.

Reference wheel SHA-256: `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. Its `libRDKitForceFieldHelpers.1.dylib` SHA-256 is `a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53`. The C++ shim calls non-public ABI symbols and must run in a disposable process against the hash-pinned wheel; it is not a supported RDKit API. The generator checks the supplied library file's hash but cannot prove which binary the dynamic loader resolved; the reproduction must use that same wheel for compilation, Python imports and `DYLD_LIBRARY_PATH`. Input-source hashes are checked by the generator. Both result fixtures are in `crates/chematic-3d/tests/fixtures/gaussian-torsion/`.

## Reproduce on macOS arm64

Extract the pinned wheel and three RDKit 2026.09.3 Gaussian parameter headers. Point `RDKIT_SITE` at the extracted wheel and `TABLE_DIR` at the directory containing the original, unmodified headers, then run:

```sh
clang++ -std=c++17 -dynamiclib -undefined dynamic_lookup \
  scripts/validation/rdkit_gaussian_wheel_shim.cpp \
  "$RDKIT_SITE/rdkit/.dylibs/libRDKitForceFieldHelpers.1.dylib" \
  -o /tmp/rdkit_gaussian_shim.dylib
DYLD_LIBRARY_PATH="$RDKIT_SITE/rdkit/.dylibs" python scripts/validation/rdkit_gaussian_wheel_probe.py \
  --shim /tmp/rdkit_gaussian_shim.dylib \
  --library "$RDKIT_SITE/rdkit/.dylibs/libRDKitForceFieldHelpers.1.dylib" \
  --table-dir "$TABLE_DIR" --output /tmp/rdkit-v4-all-profiles.json
cargo test -p chematic-3d --lib gaussian_torsion::tests
```

The three parameter headers are `gaussTorsionPreferences_v4.h`, `gaussTorsionPreferences_v4_smallrings.h`, and `gaussTorsionPreferences_v4_macrocycles.h` in the linked source tree. Omit `--table-dir` to regenerate the smaller 44-case fixture. NumPy and the pinned RDKit wheel must be importable by the selected Python interpreter. The source files themselves are external inputs to the generator; the compact numerical fixture contains their coefficients.
