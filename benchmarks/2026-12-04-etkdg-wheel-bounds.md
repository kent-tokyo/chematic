# ETKDG bounds on macOS arm64

We compared the published CPython 3.12 wheels of chematic 1.2.13 and RDKit 2026.9.3 on macOS 27.0.1 arm64. The 500 SMILES are sampled from the pinned RDKit.js corpus using Python `random.Random(7)`. RDKit embedded 492 single-fragment inputs using ETKDGv3 with seed 42. The [per-case results](2026-12-04-etkdg-wheel-bounds.json) include the corpus hash, environment and exclusions. The wheels have these SHA-256 hashes, checked against the locally retained PyPI metadata.

- `chematic-1.2.13-cp312-cp312-macosx_11_0_arm64.whl` — `4dbde8f3b9e2f55548ca6e6fa081022b0ecc97b698ec61ec75593d2d9d570ab6`
- `rdkit-2026.9.3-cp312-cp312-macosx_11_0_arm64.whl` — `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`

Chematic generated all 492 conformers. Coordinates matched within 0.01 Å without alignment for 206 and differed for 286. For each molecule we also compared raw and triangle-smoothed distance bounds with and without the macrocycle 1–4 configuration. All 492 matrices in each configuration differed by less than 1e-12 Å. The following numbers describe the macrocycle configuration used by ETKDGv3. The standard configuration gave the same aggregate values on this sample.

| Coordinate outcome | Count | Raw bounds exactly equal | Largest raw difference (Å) | Smoothed bounds exactly equal | Largest smoothed difference (Å) |
|---|---:|---:|---:|---:|---:|
| Match | 206 | 7 | 1.78e-15 | 7 | 3.55e-15 |
| Mismatch | 286 | 1 | 2.67e-15 | 1 | 1.42e-14 |

`CCC(CC)(CC)C(O)=O` has exactly equal raw and smoothed bounds under both configurations, yet its largest unaligned coordinate difference is 0.016166 Å. Identical bounds alone therefore do not establish coordinate parity. These results do not show which subsequent step first diverges, whether tiny differences amplify, or whether either conformer is chemically better.

A separate exploratory source build replaced the three aarch64 fused operations in `bounds.rs` with their existing non-fused alternatives. On the 286 mismatches its bounds matched exactly for 0 molecules, and the largest raw and smoothed differences were 2.0e-8 Å and 7.5e-9 Å respectively. The unmodified source build produced the same aggregate bounds differences as the wheel for these cases. This experiment changes multiple operations together and does not isolate their individual effects or measure final coordinates. It is not a proposed fix.

To reproduce the published-wheel comparison, install the specified wheels and NumPy for the interpreter and run:

```sh
python scripts/benchmarks/etkdg_bounds_wheel_differential.py --output bounds.json
```
