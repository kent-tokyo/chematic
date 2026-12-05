# Chiral-volume arithmetic and seeded ETKDG

The two macOS arm64 macrocycles whose first-attempt acceptance differs between chematic and RDKit had initial coordinates within 1.5e-14 Å. The baseline chematic debug field and the RDKit 2026.09.3 wheel nevertheless evaluate a chiral-volume contribution in a different floating-point order. This probes that contribution at shared coordinates and tests an experimental fused-arithmetic variant end to end. It does not change production code.

The wheel probe uses the private `ChiralViolationContribs` ABI and fabricated C++ objects. It checks the platform, RDKit version and library SHA-256, runs in a disposable process and deliberately skips C++ destructors. Its preflight compares an analytically known energy and finite differences. RDKit's historical gradient for this contribution is half the derivative of the stated energy; the preflight checks that convention, as does the chematic compatibility path. This experiment does not recommend that convention as a corrected energy gradient. The code is based on [RDKit 2026.09.3's contribution](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/DistGeom/ChiralViolationContribs.cpp); an unsupported ABI can fail despite the preflight.

For 2,000 deterministic synthetic 4D coordinate sets with 10,845 total terms, indices can overlap; weights are 0.2 or 1.0 and volume bounds are positive or negative. Coordinates are artificial, not conformers. Separately, 44 cases use the two exposed macrocycle examples' 3D initial coordinates padded with a zero fourth component. Each applicable tetrahedral center is probed with both signs and synthetic bounds, plus one aggregate per molecule; this does **not** assert that the terms or coordinates equal the actual embedding's internal chiral constraints. Source calculations are extracted standalone Rust debug builds and are not an inspection of the chematic release wheel. A local debug check directly compared the extracted baseline with chiral-only production `DgField`: energies and every gradient component were bitwise equal for all 2,000 synthetic and 44 macrocycle-derived inputs. This does not verify embedding construction or release-wheel arithmetic; the instrumented source and wrapper are in the extended data directory.

| Shared inputs | Variant | Exact energies | Exact full gradients |
| --- | --- | ---: | ---: |
| Synthetic | Baseline | 913/2,000 | 112/2,000 |
| Synthetic | Fused | 2,000/2,000 | 2,000/2,000 |
| Two macrocycle-derived sets | Baseline | 36/44 | 8/44 |
| Two macrocycle-derived sets | Fused | 44/44 | 44/44 |

The synthetic baseline's maximum absolute energy and gradient-component differences were 2.33e-10 and 3.64e-11; the fused variant matched exactly on these inputs. The energy/gradient calculations and their wheel-specific ABI are in [the data directory](2026-12-05-etkdg-chiral-arithmetic/). This does not prove that floating-point order is the cause of any full-embedding discrepancy.

## Full-embedding comparison

On one macOS arm64 host with CPython 3.12.13 and seed 42, the same-source baseline release wheel and a local release wheel with only the experimental chiral FMA patch both embedded all RDKit-eligible cases from the two exposed 500-row slices. The follow-up excludes the first draw's SMILES but comes from the same corpus; it is not a sealed holdout.

| Sample / arm | Eligible | Unaligned <0.01 Å | Symmetry RMSD <0.01 Å | Symmetry RMSD <0.1 Å | Symmetry RMSD p95 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original / baseline | 492 | 206 | 331 | 454 | 0.2471 |
| Original / fused | 492 | 205 | 329 | 454 | 0.2107 |
| Follow-up / baseline | 494 | 220 | 325 | 449 | 0.4644 |
| Follow-up / fused | 494 | 219 | 326 | 450 | 0.5187 |

The original sample had all 198 specified stereo labels matched in both arms. In the follow-up both RDKit and both chematic arms matched 220 of 221 labels, with the same one unassigned and no inferred inversions. Symmetry-aware RMSD uses proper rotations and bounded stereo-preserving graph automorphisms, without resonance equivalence. No candidate is adopted: metrics change in both directions and these corpus slices are exposed. RMSD against RDKit does not establish experimental accuracy or physical quality. Linux and published candidate-wheel behavior were not tested.

Baseline and candidate wheel SHA-256 values are `603cec63bc3d962e8cea983f7f0098d26ef6f84ff987b32d7b9b6767ac9242c4` and `83ed84a1edcc3f6e0bbd917411c53b48eb042c2ab03fe91317f105e2d76c8270`; RDKit wheel SHA-256 is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. Per-case rows, exclusions, stereochemical checks and comparison summaries are compressed in the data directory. The source base is #1495 commit `0b4176d195ae3baef3c57c8884c1525024b1ad96`, with `CARGO_PROFILE_RELEASE_LTO=false`; the experimental patch is a zero-context diff and must be applied only to that clean base. No physical-energy, MMFF or performance claim follows from this test.

## Reproduction

Install the pinned macOS arm64 RDKit wheel and NumPy into CPython 3.12. In a disposable process, from the repository root:

```sh
bench=benchmarks/2026-12-05-etkdg-chiral-arithmetic
python "$bench/generate-synthetic.py" /tmp/chiral-input.json
python "$bench/wheel-probe.py" /tmp/chiral-input.json /tmp/chiral-wheel.json
rustc --edition=2021 -C opt-level=0 --crate-type cdylib "$bench/chiral-baseline.rs" -o /tmp/chiral-base.dylib
rustc --edition=2021 -C opt-level=0 --crate-type cdylib "$bench/chiral-fma.rs" -o /tmp/chiral-fma.dylib
ETKDG_CHIRAL_DYLIB=/tmp/chiral-base.dylib python "$bench/compare.py" /tmp/chiral-input.json /tmp/chiral-wheel.json /tmp/chiral-base.json
ETKDG_CHIRAL_DYLIB=/tmp/chiral-fma.dylib python "$bench/compare.py" /tmp/chiral-input.json /tmp/chiral-wheel.json /tmp/chiral-fma.json
```

To repeat the macrocycle-derived probes, decompress `macrocycle-input.json.gz` and use it in place of `/tmp/chiral-input.json`. The synthetic generator output SHA-256 is `c869137d25dfc7a31d9b01bc2f13416ea6d05a9b9edd68e2fdb7f28cf99afb87`; the pinned RDKit DistGeometry library SHA-256 is `ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c`. Both standalone variants passed their analytic and finite-difference preflights; saved synthetic input and result files can be decompressed and examined without running the ABI probe.

For full embedding, in a clean checkout at `0b4176d19`, verify and apply the zero-context `chiral-fma.patch` in the data directory using `git apply --unidiff-zero --check` and `git apply --unidiff-zero`, then build and extract a CPython 3.12 wheel with `CARGO_PROFILE_RELEASE_LTO=false maturin build --manifest-path crates/chematic-py/Cargo.toml --release`. Run `scripts/benchmarks/etkdg_wheel_quality_differential.py --sample 500 --output /tmp/original.json`, and again with `--sample-seed 19 --exclude-sample-seed 7 --output /tmp/followup.json`. A comparison requires matching reference metadata, including platform and Python version; rebuild both baseline and candidate for another environment. The measured script differed from the repository script only in its local corpus-root assignment.

## Gradient consistency and experimental-reference follow-up

A separate experimental patch doubled the chiral-volume and fourth-coordinate gradients to match the derivatives of their stated energies. One combined analytic geometry passed a central finite-difference check. Compared with the unmodified local baseline, it embedded all 492 and 494 previously exposed corpus cases, but unaligned 0.01 Å coordinate matches to the RDKit wheel fell from 206 to 200 and from 220 to 216. Symmetry-aware heavy-atom RMSD p95 changed from 0.2471 to 0.8564 Å and from 0.4644 to 1.4004 Å. Both wheels preserved all 198 checked specified stereo labels in the first sample; in the second both had the same one unassigned among 221, with no inferred inversion.

Unminimized RDKit MMFF94 energies on each generated geometry changed in both directions. Among 479 and 482 parameterized cases, the corrected wheel was lower by over 0.01 kcal/mol on 20 and 25 cases and higher on 26 and 33; 13 and 12 inputs lacked parameters. These are model scores on different coordinates, not experimental energy or a same-coordinate implementation comparison.

Against the previously exposed 404-record Platinum development split, two records failed input identity checks and the other 402 embedded successfully. Reference heavy-atom RMSD ≤1 Å occurred for 98/404 RDKit, 96/404 baseline and 94/404 corrected; medians on valid inputs were 1.62716, 1.63145 and 1.60366 Å, and p95 values were 3.44303, 3.43582 and 3.45968 Å. The corrected and baseline runs shared 91 hits, with three corrected-only and five baseline-only. All 519 checked stereo labels were retained in every arm. The heuristic geometry screen flagged 11, 9 and 11 conformers respectively; a flag alone does not establish an invalid structure. The mirror coordinates have not been independently verified against the original archive, and these exposed inputs are not a holdout.

The patch is not adopted: the results do not establish an overall quality improvement or justify changing default compatibility. [Extended evidence](2026-12-05-etkdg-chiral-arithmetic/extended/) contains the patch, compressed per-case data and probe scripts, together with the environment and reproducibility limits.
