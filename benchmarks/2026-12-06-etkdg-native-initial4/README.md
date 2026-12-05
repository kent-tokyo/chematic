# Wheel-assisted four-dimensional initial coordinates

The earlier [two-macrocycle diagnostic](../2026-12-06-etkdg-stereo-trajectory/README.md)
used chematic's fourth coordinates because RDKit's public `onlyInitialEmbedding`
interface exposes only XYZ. This experiment calls the pinned RDKit wheel's
native `pickRandomDistMat` and `computeInitialCoords` functions using the same
serialized bounds, four-dimensional point objects and seed as the source-side
first attempt. It compares their fourth coordinates without minimizing.

This is a **wheel-assisted, private-ABI diagnostic**. The adapter invokes the
wheel's actual native random-distance and initial-coordinate functions with a
fresh global seeded random source; it does not instrument the full embedding
function's private local RNG, fourth coordinates, or chiral-set construction.
Agreement of its first three coordinates with the public API is an independent
witness, but does not itself prove the hidden fourth coordinates or chiral sets
of a full RDKit embedding. The harness uses fabricated C++ objects and private
ABI and must be run in an isolated disposable process on the pinned wheel.

## Cases and results

The fixed sample is the 492 RDKit-embeddable inputs from the
[macOS wheel record](../2026-12-04-etkdg-macos-wheel-cases.md). A test-only
source probe at revision `4defcb251ace0d17b454fd02fe27eb7729bef842` generated
seed-42 first-attempt bounds and initial coordinates. Of the 492 inputs, 445
had no source chiral sets and are not 4D cases in this experiment. The
remaining 47 are all accounted for: both implementations initialized 14 and
both rejected initialization for 33. The 33 failures are first attempts, not
full-embedding failures. Two previously exposed macrocycles (indices 8 and
339 in the separate #1588 sample) were also checked; both initialized.

For these 49 inputs, bounds from the source and RDKit's public
`GetMoleculeBoundsMatrix(..., useMacrocycle14config=True)` differed by at most
1.43e-14 Å. With either the source bounds or RDKit's own bounds, the public
one-attempt initial-embedding status agreed with the source and wheel adapter
for all 49 cases. For the 16 successful cases:

| Comparison | Maximum absolute difference |
| --- | ---: |
| Source vs wheel-adapter XYZ, identical source bounds | 3.38e-14 Å |
| Source vs wheel-adapter fourth coordinate, identical source bounds | 1.07e-14 Å |
| Public initial XYZ vs wheel adapter, identical source bounds | 0 |
| Public initial XYZ vs wheel adapter, public bounds | 1.96e-14 Å |

On these cases the fourth coordinates generated through the wheel adapter are
therefore close to the source values, narrowing the investigation of the
previously observed divergence. Differences at this scale can still be
amplified during optimization, and this result does not identify the first
end-to-end divergence or establish parity for the full dataset. The source and
wheel chiral constraints, subsequent minimization, published chematic wheel,
Linux and conformer quality are not tested here. The 33 first-attempt failures
provide status comparisons but no fourth-coordinate comparison.

The source is a Rust debug test build, not the published chematic wheel. RDKit
is the macOS arm64 CPython 3.12 wheel `2026.09.3` (SHA-256
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`);
the driver checks wheel and installed native file hashes. Host: macOS 27.0.1
arm64, CPython 3.12.13, NumPy 2.3.5, Rust 1.100.0. The source input archive,
test-only patch, adapter, case-level comparisons and hashes are retained here.
`check.py` validates the archived inputs and counts. The comparator was
repeated byte-for-byte on the same host.

## Reproduce

Only run the native adapter in a disposable child process, never in a process
with valuable state. The driver verifies platform, input and pinned wheel file
hashes before calling it. Build the shim from this directory on macOS arm64:

```sh
clang++ -std=c++17 -O2 -dynamiclib benchmarks/2026-12-06-etkdg-native-initial4/wheel-shim.cpp -o /tmp/etkdg-native-initial.dylib
python benchmarks/2026-12-06-etkdg-native-initial4/compare.py \
  --wheel /path/to/rdkit-2026.9.3-cp312-cp312-macosx_11_0_arm64.whl \
  --shim /tmp/etkdg-native-initial.dylib --output /tmp/native-initial4.json
python benchmarks/2026-12-06-etkdg-native-initial4/check.py
```

Use the pinned RDKit and NumPy environment for the comparator. To regenerate
source-side states, apply `source-diagnostic.patch` only in a disposable clean
checkout of the recorded revision, and execute:

```sh
NATIVE4_CASES="$PWD/benchmarks/2026-12-04-etkdg-macos-wheel-cases.json" \
NATIVE4_OUTPUT=/tmp/native4-source.json \
cargo test --locked -p chematic-3d --lib temporary_wheel_4d_initial_probe -- --nocapture
```

The uncompressed output has SHA-256
`af0a31b3ebb3da57896de94b2af12ed55419386090ee403de57f6b39e90632c5`.
The second pair of macrocycle states is the unchanged archived input from the
parent diagnostic.
