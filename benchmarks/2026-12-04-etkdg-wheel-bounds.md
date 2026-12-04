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

## Initial coordinates and plain distance geometry

The same wheel run also compared RDKit's `onlyInitialEmbedding=True` against `rdkit_embed_initial`. For all 492 molecules the largest unaligned coordinate difference was below 1e-12 Å. The maximum over the set was 3.10e-14 Å. For `CCC(CC)(CC)C(O)=O` it was 2.66e-15 Å. These are independently generated initial embeddings. They can represent different attempts if an implementation rejects an earlier attempt, so the measurement alone does not isolate individual arithmetic operations.

With experimental torsion preferences and basic knowledge both disabled, the complete distance-geometry embedding was within 0.01 Å for 438/492 molecules, and within 1e-8 Å for 307/492. Both implementations generated all 492 conformers in this mode. The maximum coordinate difference was 0.4093 Å. For the bounds-identical molecule above the difference was 1.95e-10 Å. Thus, discrepancies can occur during plain distance geometry, while this particular molecule's larger ETKDG difference arises later in the full workflow or from the sensitivity of its subsequent optimization.

A further source-build probe used `rdkit_dg_gen.py` and `rdkit_dg_check.rs` with RDKit's own smoothed bounds supplied to both implementations. Of the 286 molecules whose full ETKDG coordinates differed, 117 matched within 1e-8 Å in this plain-DG probe and 169 did not. This probe uses the separate plain `EmbedParameters` defaults and Rust source build, so its counts are not directly comparable with the published-wheel ETKDGv3 experiment above. Supplying identical bounds reduces one input difference but leaves the independently generated initial positions and optimization arithmetic to investigate.

Three arm64 fused multiply-add experiments, their per-case comparisons and test patches are recorded in [ETKDG FMA probes](2026-12-04-etkdg-fma-probe/README.md). None of these exploratory changes was adopted.
