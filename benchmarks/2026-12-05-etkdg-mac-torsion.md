# macOS arm64 ETKDG torsion arithmetic probe

This diagnostic compares the macOS arm64 RDKit 2026.09.3 published wheel with chematic source at `0b4176d195ae3baef3c57c8884c1525024b1ad96` (PR #1495). It uses the identical 20 pre-existing shared-coordinate cases and 50 individual torsion terms from the [Linux wheel probe](2026-12-04-etkdg-linux-x86/README.md), not generated conformers. The cases are four molecules with five seeds each. Exact means numeric `f64` equality, not tolerance-based agreement.

| Source calculation | Aggregate energy | Term energy | Aggregate whole gradient | Term whole gradient |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 7/20 | 27/50 | 0/20 | 1/50 |
| Fused energy polynomial only | 12/20 | 34/50 | 0/20 | 1/50 |
| Fused angle calculation and energy polynomial | 20/20 | 50/50 | 0/20 | 1/50 |
| Fused energy and gradient arithmetic | 20/20 | 50/50 | 20/20 | 50/50 |

Baseline maximum absolute energy and gradient-component differences were 2.84e-14 and 4.27e-14 respectively. The prior Linux x86-64 wheel versus macOS debug source comparison matched all aggregate and individual term values exactly on these same coordinates. The macOS wheel's ARM64 instructions contain fused operations in its torsion angle and energy calculations; the patches reproduce that order for this local test. This neither identifies the cause of the 492-case embedding discrepancy nor proves that changing the arithmetic improves end-to-end behavior. Only the full experimental patch also reproduces the wheel gradient on these inputs. The patches are diagnostic artifacts and are not applied to production code. There is no Linux arm64 or physical-conformer-quality claim.

The macOS wheel SHA-256 is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The private probe checks ForceFieldHelpers library SHA-256 `a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53` and ForceField SHA-256 `9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398`. It constructs private C++ objects through an ABI-dependent `ctypes` layout; run it only as a disposable child process with exactly those libraries. Its orthogonal-torsion and 12-component finite-difference preflight passed. Hash checks and this preflight do not make an unsupported ABI generally safe.

## Reproduction

Use a disposable macOS arm64 checkout of the specified commit, CPython 3.12 and the hash-verified wheel. The Linux-wheel JSON in the checkout supplies the shared inputs. The macOS probe does not require running Linux; the Linux comparison was originally collected in x86-64 Docker emulation on an arm64 host.

```sh
input="$PWD/benchmarks/2026-12-04-etkdg-linux-x86/torsion-wheel-energy-grad.json"
python scripts/benchmarks/etkdg_mac_wheel_torsion_probe.py "$input" /tmp/mac-wheel.json
ETK_TORSION_INPUT="$input" ETK_TORSION_OUTPUT=/tmp/source-baseline.json cargo test -p chematic-3d compare_wheel_torsion_energy_grad --lib -- --ignored
# In separate clean copies, use git apply --unidiff-zero to apply either
# energy-only-fma.patch or energy-and-angle-fma.patch,
# then rerun the same cargo test with a distinct ETK_TORSION_OUTPUT.
python scripts/benchmarks/compare_etkdg_mac_torsion.py /tmp/mac-wheel.json /tmp/source-baseline.json /tmp/source-energy.json /tmp/source-energy-and-angle.json
```

[Inputs, patches and measured outputs](2026-12-05-etkdg-mac-torsion/) are retained. Verify both candidate patches against a clean checkout; they are alternatives and must not be applied together. The ignored Rust probe and wheel inputs are inherited from #1495, so this record depends on that PR.

The full experimental patch `torsion-all-fma.patch` is another alternative; apply it with `git apply --unidiff-zero` to the clean base, not on top of either previous patch. It changes both gradient modes for this experiment and has not been assessed as a production implementation.


## End-to-end wheel checks

The all-fused diagnostic patch was built as a macOS arm64 CPython 3.12 release wheel and compared with a local unpatched wheel built from the same commit and configuration (`CARGO_PROFILE_RELEASE_LTO=false`). SHA-256 values: baseline `603cec63bc3d962e8cea983f7f0098d26ef6f84ff987b32d7b9b6767ac9242c4`, candidate `dca77197d2b12898d315d4ec844abdd88811b8d238dd769f64e60dd8d9b19b0a`. Both use the same published RDKit wheel and corpus. Seed 7 is the original 500-row sample; seed 19 samples after removing all original selected SMILES. This is a follow-up slice from the same exposed corpus, not a sealed holdout. Multi-fragment and RDKit embedding failures were excluded.

| Sample / arm | Eligible | Unaligned <0.01 Å | Symmetry RMSD <0.01 Å | Symmetry RMSD <0.1 Å | Symmetry RMSD p95 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original / baseline | 492 | 206 | 331 | 454 | 0.2471 |
| Original / fused | 492 | 205 | 332 | 453 | 0.2644 |
| Follow-up / baseline | 494 | 220 | 325 | 449 | 0.4644 |
| Follow-up / fused | 494 | 219 | 321 | 449 | 0.4786 |

Both arms embedded all eligible inputs. On the original sample both reproduced all 198 specified stereo labels using RDKit's 3D oracle. On the follow-up both reproduced 220 of 221 labels, with no inversions and the same one unassigned bridgehead nitrogen documented in the [earlier experiment](2026-12-05-bridgehead-nitrogen/README.md). No symmetry search hit the 10,000-match cap. The RMSD oracle uses proper rotations and exact bond representations and does not assess experimental or physical geometry quality. Results do not support adopting this patch.

To reproduce, build and extract the baseline and full-patch wheels separately; run `scripts/benchmarks/etkdg_wheel_quality_differential.py --sample 500 --output result.json` for each, and repeat with `--sample-seed 19 --exclude-sample-seed 7`. Run `scripts/benchmarks/compare_etkdg_quality_runs.py baseline.json candidate.json` for each matching pair. The [per-case outputs and comparisons](2026-12-05-etkdg-mac-torsion/) record exact inputs, exclusions, graph checks, symmetry and stereo. These are one-host exploratory measurements, not general accuracy or performance claims.

## Combined arithmetic experiments

Two additional local release wheels combine the torsion FMA patch with BFGS arithmetic and, separately, also with distance bounds, distance-field and inversion FMA experiments. The two patches in [combined-arithmetic](2026-12-05-etkdg-mac-torsion/combined-arithmetic/) are **alternatives**, applied individually to clean `0b4176d19`. They use zero-context diffs and must be applied only to the stated clean base. They are diagnostic artifacts, not production changes. Their effect was measured against the same baseline wheel, RDKit wheel, two exposed corpus slices and comparison oracle above.

| Sample / arm | Eligible | Unaligned <0.01 Å | Symmetry RMSD <0.01 Å | Symmetry RMSD <0.1 Å | Symmetry RMSD p95 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original / baseline | 492 | 206 | 331 | 454 | 0.2471 |
| Original / torsion + BFGS | 492 | 207 | 330 | 455 | 0.2406 |
| Original / all arithmetic | 492 | 208 | 330 | 449 | 0.2974 |
| Follow-up / baseline | 494 | 220 | 325 | 449 | 0.4644 |
| Follow-up / torsion + BFGS | 494 | 213 | 327 | 452 | 0.6338 |
| Follow-up / all arithmetic | 494 | 216 | 330 | 454 | 0.3085 |

All arms embedded all eligible molecules. For both candidates the original sample retained all 198 specified labels; in the follow-up RDKit and both candidates assigned 220 of 221, with the same bridgehead nitrogen unassigned and no inferred inversion. The symmetry oracle allows proper rotations and bounded stereochemistry-preserving automorphisms, without resonance equivalence. Neither candidate shows consistent improvement; neither should be adopted on these results. These exposed slices are from the same corpus, with one seed on one macOS arm64 host. Coordinate agreement and RMSD against RDKit are not experimental geometry accuracy. The shared BFGS changes can affect MMFF and were not tested on MMFF in these combined experiments.

The baseline wheel SHA-256 is `603cec63bc3d962e8cea983f7f0098d26ef6f84ff987b32d7b9b6767ac9242c4`. Torsion-plus-BFGS and all-arithmetic local wheel hashes are `4cc95fbde87f413682117f388c401931f12543739264ab5b6ad3fad8ea356637` and `1304c9777bfc79b479262ebe5656d60466cd21667a1cf16b6bdad113319519ca`; the RDKit wheel hash is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. Per-case candidate results and comparison summaries are in the linked directory; the baseline rows remain in this benchmark's parent directory. The uncompressed result SHA-256 values are `8c6d187c64622304464e912cf19442d8d9ce677c0afbb43d24a59e990bc93d17`, `f1649f5f33e7632a09f2b7bfe7a862ec2e94615b4154236ecd4b59809761c2f1`, `495fe412df4784cc4e989b5c594f77d742b4cfc176f1bf689294cf7f71aba9f9`, and `bee438ce247f5a8dae58bc7fc7ca115f4f09e8b9ad04c39beac1716336476b3f`, in table-arm order.

To reproduce, use separate clean checkouts at `0b4176d19` and apply exactly one patch per candidate, for example:

```sh
git apply --unidiff-zero --check /absolute/path/to/torsion-bfgs.patch
git apply --unidiff-zero /absolute/path/to/torsion-bfgs.patch
CARGO_PROFILE_RELEASE_LTO=false maturin build --manifest-path crates/chematic-py/Cargo.toml --release --interpreter /path/to/python3.12 --out /tmp/etkdg-wheel
python scripts/benchmarks/etkdg_wheel_quality_differential.py --sample 500 --output /tmp/original.json
python scripts/benchmarks/etkdg_wheel_quality_differential.py --sample 500 --sample-seed 19 --exclude-sample-seed 7 --output /tmp/followup.json
python scripts/benchmarks/compare_etkdg_quality_runs.py /absolute/path/to/quality-original-baseline.json /tmp/original.json --output /tmp/compare-original.json
```

Install or extract the chosen wheel, the pinned RDKit wheel and NumPy into the Python environment before running the benchmark. The comparison requires matching reference metadata, including Python and platform; on a different host build a fresh baseline and candidate under identical conditions. The measured local script differed from the checked-in benchmark only in its absolute corpus-root assignment. The all-arithmetic build emitted an unused-function warning; its combined patch was manually composed after a context-free patch initially applied at the wrong offsets, then compiled successfully and passed `git diff --check`. These measurements do not establish Linux behavior or general cross-platform parity.

### Isolated torsion-only minimization

For molecules with at least six RDKit rotatable bonds from the two exposed samples, use seed-42 RDKit plain-DG coordinates and RDKit-selected experimental torsions as shared inputs. One original molecule had no torsion terms and was excluded; 137 and 152 remained. Independently restart minimization at limits 1, 2, 4, 8–16 and 32, producing 1,781 and 1,976 runs. A standalone debug Rust build with the torsion-plus-BFGS arithmetic above matched macOS RDKit's coordinates and termination status numerically on all 3,757 runs. With torsion FMA only, exact coordinate matches at one iteration were 46/137 and 59/152, falling to 1/137 and 5/152 at two iterations. This isolated field does not trace the complete ETKDG force field; the full-wheel results above do not support adopting the combination.

The RDKit measurement fabricates private C++ force-field objects and uses an independently implemented `Point3D` vtable. It is ABI-dependent, deliberately skips destructors and must be run in a disposable process using the hash-pinned macOS arm64 wheel. Its energy/gradient preflight checks finite differences. For the earlier 260 shared-input runs, its statuses matched the Linux wheel and all coordinates were within 1e-6 Å (maximum 6.82e-13 Å); the original extracted Rust baseline reproduced all 260 corresponding source-diagnostic coordinates and statuses exactly. All 3,757 new RDKit results had torsion energy no higher than the shared start within 1e-8. These checks do not prove ABI safety, general implementation correctness or physical geometry quality. Inputs were selected after inspecting the full-ETKDG sample and are not independent validation.

The compressed shared inputs, wheel results and per-restart comparisons, plus the extracted standalone Rust and C++ shim, are in [combined-arithmetic](2026-12-05-etkdg-mac-torsion/combined-arithmetic/). To reproduce the isolated calculation on macOS arm64 with the pinned RDKit wheel and NumPy installed, from the repository root:

```sh
bench=benchmarks/2026-12-05-etkdg-mac-torsion/combined-arithmetic
gzip -dc "$bench/torsion-input-original.json.gz" > /tmp/torsion-input.json
clang++ -std=c++17 -dynamiclib "$bench/etkdg-point-vtable.cpp" -o /tmp/etkdg-point-vtable.dylib
rustc --edition=2021 -C opt-level=0 --crate-type cdylib "$bench/etkdg-torsion-min-allfma.rs" -o /tmp/etkdg-torsion-min.dylib
ETKDG_POINT_VTABLE_DYLIB=/tmp/etkdg-point-vtable.dylib python "$bench/wheel-minimization.py" /tmp/torsion-input.json /tmp/torsion-wheel-min.json
ETKDG_STANDALONE_DYLIB=/tmp/etkdg-torsion-min.dylib python "$bench/minimization-compare.py" /tmp/torsion-input.json /tmp/torsion-wheel-min.json /tmp/torsion-comparison.json
```

Repeat using `torsion-input-followup.json.gz` for the second sample. The scripts accept uncompressed JSON; the checked-in wheel output and comparisons can be decompressed to inspect or compare without rerunning the private ABI probe. The standalone Rust includes extracted source and the two diagnostic patches, not an interface to the published chematic wheel. The original uncompressed inputs have SHA-256 `7b5870b0cc871e7a1a3229754e3ae44097b2dc273bbea45b521c71b6d2c1bfa5` and `7903c27e46c14f80bda228511394825a7fe7a107ad8813877292a55a68a528e1`; comparison outputs have SHA-256 `23d36117f523bfd2469044bd96832d55814b3907325884066843b9e5788d2ab1` and `9e3c296b97b66760c6cb30857a4f5c9333f1ba1dbab3fba0664d33995aa7f800`.
