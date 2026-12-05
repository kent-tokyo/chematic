# ETKDG bounds on macOS arm64

We compared the published CPython 3.12 wheels of chematic 1.2.13 and RDKit 2026.9.3 on macOS 27.0.1 arm64. The 500 SMILES are sampled from the pinned RDKit.js corpus using Python `random.Random(7)`. RDKit embedded 492 single-fragment inputs using ETKDGv3 with seed 42. The [per-case results](2026-12-04-etkdg-wheel-bounds.json) include the corpus hash, environment and exclusions. The wheels have these SHA-256 hashes, checked against the locally retained PyPI metadata.

- `chematic-1.2.13-cp312-cp312-macosx_11_0_arm64.whl` — `4dbde8f3b9e2f55548ca6e6fa081022b0ecc97b698ec61ec75593d2d9d570ab6`
- `rdkit-2026.9.3-cp312-cp312-macosx_11_0_arm64.whl` — `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`

Chematic generated all 492 conformers. Coordinates matched within 0.01 Å without alignment for 206 and differed for 286. For each molecule we also compared raw and triangle-smoothed distance bounds with and without the macrocycle 1–4 configuration. All 492 matrices in each configuration differed by less than 1e-12 Å. The following numbers describe the macrocycle configuration used by ETKDGv3. The standard configuration gave the same aggregate values on this sample.

## Alignment and specified stereochemistry

An independent rerun of the same 500-row sample used these published wheels and seed 42. Six multi-fragment inputs were excluded and RDKit failed to embed two; both tools generated a conformer for all 492 remaining inputs. Atomic numbers and undirected connectivity agreed at every corresponding atom index. The same 206 cases met the unaligned 0.01 Å criterion as in the earlier run.

For each pair, a fixed-index Kabsch fit uses a proper rotation and translation, with no reflection or symmetry-related atom permutation. Heavy-atom fitting and all-atom fitting are independent. The heavy-atom RMSD median, 95th percentile and maximum were 0.0030, 0.2648 and 2.9803 Å; 331/492 were below 0.01 Å and 454/492 below 0.1 Å. For all atoms, the corresponding values were 0.0072, 0.4383 and 3.1192 Å. Fixed-index RMSD can overstate differences for symmetry-equivalent atoms; it is not a conformational energy or quality metric.

An additional rerun considers heavy-atom graph automorphisms before fitting. Mappings must preserve atomic number, isotope, formal charge, radical count, aromaticity, attached hydrogen count, bond type, dative direction and specified stereochemistry; RDKit enumerates at most 10,000 candidates, and the identity is always included. Fitting allows proper rotation and translation, but no reflection. It uses the exact input bond representation, without adding resonance-equivalent mappings. No case reached the enumeration cap (maximum 768 mappings). The symmetry-aware heavy-atom RMSD median, 95th percentile and maximum were **0.0030, 0.2471 and 2.4826 Å**. As with fixed indices, 331/492 were below 0.01 Å and 454/492 below 0.1 Å; five cases improved by over 1e-6 Å. The metric is sensitive to the mapping rules and numerical alignment tolerance and is not a conformer-quality or energy assessment. The original fixed-index results and stereo outcomes were unchanged on the rerun. Tests cover a symmetric permutation, isotope labels, the enumeration cap, and reflected specified stereo.

The RDKit molecular graph provides the input CIP labels and the 3D stereo oracle for both coordinate sets. Across 70 molecules with specified labels, 167 atom labels and 31 double-bond labels were checked. Both tools preserved all 198 labels in their generated 3D coordinates: no checked label was inverted or unassigned. The remaining molecules do not contribute to that stereo count. Unspecified stereo, other stereochemical classes and chemically valid geometry are outside this check. [Per-case data](2026-12-04-etkdg-wheel-quality/cases.json) retain exclusions, labels, RMSDs and outcomes. The 3D-label oracle was checked with a reflected tetrahedral example and an E/Z bond rotation; the RMSD implementation was checked with rigid rotation and reflection.

Reproduce with both specified wheels and NumPy installed:

```sh
python scripts/benchmarks/etkdg_wheel_quality_differential.py --output quality.json
python -m unittest discover -s scripts/benchmarks/tests -p test_etkdg_wheel_quality_differential.py
```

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

Arm64 fused multiply-add experiments, their per-case comparisons and test patches are recorded in [ETKDG FMA probes](2026-12-04-etkdg-fma-probe/README.md). None of these exploratory changes was adopted.

The published Linux x86-64 wheels were also checked on an emulated host; see the [wheel results and limitations](2026-12-04-etkdg-linux-x86-wheel.md).
