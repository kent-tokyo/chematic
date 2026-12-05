# macOS arm64 ETKDG torsion arithmetic probe

This diagnostic compares the macOS arm64 RDKit 2026.09.3 published wheel with chematic source at `0b4176d195ae3baef3c57c8884c1525024b1ad96` (PR #1495). It uses the identical 20 pre-existing shared-coordinate cases and 50 individual torsion terms from the [Linux wheel probe](2026-12-04-etkdg-linux-x86/README.md), not generated conformers. The cases are four molecules with five seeds each. Exact means numeric `f64` equality, not tolerance-based agreement.

| Source calculation | Aggregate energy | Term energy | Aggregate whole gradient | Term whole gradient |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 7/20 | 27/50 | 0/20 | 1/50 |
| Fused energy polynomial only | 12/20 | 34/50 | 0/20 | 1/50 |
| Fused angle calculation and energy polynomial | 20/20 | 50/50 | 0/20 | 1/50 |

Baseline maximum absolute energy and gradient-component differences were 2.84e-14 and 4.27e-14 respectively. The prior Linux x86-64 wheel versus macOS debug source comparison matched all aggregate and individual term values exactly on these same coordinates. The macOS wheel's ARM64 instructions contain fused operations in its torsion angle and energy calculations; the patches reproduce that order for this local test. This neither identifies the cause of the 492-case embedding discrepancy nor proves that changing the arithmetic improves end-to-end behavior. Gradients remain different. The patches are diagnostic artifacts and are not applied to production code. There is no Linux arm64 or physical-conformer-quality claim.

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
