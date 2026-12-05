# macOS arm64 ETKDG inversion arithmetic probe

The UFF inversion term enforces local planarity in the basic-knowledge phase. This experiment compares the pinned macOS arm64 RDKit 2026.09.3 wheel's private inversion implementation with chematic source at #1495 commit `0b4176d195ae3baef3c57c8884c1525024b1ad96`, using the same plain-distance-geometry coordinates as the [torsion probe](2026-12-04-etkdg-linux-x86/README.md). The 20 coordinate sets cover four previously exposed molecules and five seeds each. RDKit-selected degree-3 sp2 C/N/O centers provide 225 center/seed instances and three inversion permutations each, with scale 10: 675 individual terms. Center indices, atomic numbers and carbonyl flags agree with chematic's source selection on all four molecules; neighbor order and the entire field construction were not independently checked.

| Source evaluation | Exact energy | Exact whole gradient |
| --- | ---: | ---: |
| Baseline | 620/675 | 11/675 |
| Fused energy and gradient arithmetic | 675/675 | 675/675 |

Baseline maximum absolute energy and gradient-component differences are 1.87e-14 and 8.53e-14. Exact means numeric `f64` equality. The source patch emulates fused operations in the macOS wheel's inversion calculation, and is retained for investigation only. The result does not establish that the published chematic wheel contains the same source calculation, or that the full force field and optimizer follow the same trajectory.

## Full-embedding comparison

Locally built CPython 3.12 source wheels from the same base and release configuration were tested on macOS arm64 with RDKit 2026.09.3, explicit hydrogens, ETKDGv3 and seed 42. The first sample draws 500 rows with seed 7; the follow-up draws 500 with seed 19 after removing all SMILES in the first draw. The follow-up comes from the same exposed corpus, not a sealed holdout. Six or eight inputs were excluded due to fragments or RDKit embedding failure. The baseline wheel was built from #1565 commit `bd19591f7`, whose only changes relative to the base are diagnostic records and scripts; candidate source adds the [experimental patch](2026-12-05-etkdg-mac-inversion/all-fused.patch). Baseline and candidate SHA-256: `603cec63bc3d962e8cea983f7f0098d26ef6f84ff987b32d7b9b6767ac9242c4` and `dce09f396d2b195852c64bcadd66de7b956a9656084187ab64d7b5e14ead3e9b`, respectively.

| Sample / arm | Eligible | Unaligned <0.01 Å | Symmetry RMSD <0.01 Å | Symmetry RMSD <0.1 Å | Symmetry RMSD p95 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original / baseline | 492 | 206 | 331 | 454 | 0.2471 |
| Original / fused | 492 | 203 | 334 | 453 | 0.2658 |
| Follow-up / baseline | 494 | 220 | 325 | 449 | 0.4644 |
| Follow-up / fused | 494 | 219 | 322 | 452 | 0.5642 |

Both arms embedded all eligible inputs. RDKit's 3D oracle recovered all 198 specified labels on the original sample; on the follow-up it recovered 220/221 with zero inversions and one shared unassigned bridgehead nitrogen, as in the [prior analysis](2026-12-05-bridgehead-nitrogen/README.md). No symmetry search hit the 10,000-match cap. Symmetry-aware RMSD uses exact bond representations and proper rotations; it is not a physical-quality measure. These mixed results do not justify adopting the patch. [Per-case results and comparisons](2026-12-05-etkdg-mac-inversion/) are retained.

## Reproduction and limits

Use a disposable macOS arm64 checkout of the base commit, CPython 3.12, NumPy and the RDKit wheel SHA-256 `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The wheel script verifies ForceField library SHA-256 `9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398` and runs a 12-component finite-difference preflight. It constructs private C++ objects using an unsupported ABI; use only a disposable child process and the exact pinned library. Hash and preflight checks do not make this ABI generally safe.

```sh
python scripts/benchmarks/etkdg_mac_inversion_probe.py benchmarks/2026-12-04-etkdg-linux-x86/torsion-wheel-energy-grad.json /tmp/inversion-wheel.json
# In separate clean source copies apply either baseline-probe.patch or all-fused.patch
# from the accompanying directory with git apply --unidiff-zero.
ETK_INVERSION_INPUT=/tmp/inversion-wheel.json ETK_INVERSION_OUTPUT=/tmp/source.json cargo test -p chematic-3d compare_wheel_inversion_energy_grad --lib -- --ignored
python scripts/benchmarks/compare_etkdg_mac_inversion.py /tmp/inversion-wheel.json /tmp/source.json
```

The fused patch includes an ignored `compare_inversion_selection` test for the four selected molecules. The two patches are alternatives and must not be applied together. For full embeddings build separate CPython 3.12 release wheels with `CARGO_PROFILE_RELEASE_LTO=false`, then run `scripts/benchmarks/etkdg_wheel_quality_differential.py --sample 500 --output result.json` in each environment; repeat with `--sample-seed 19 --exclude-sample-seed 7` and compare matching results with `scripts/benchmarks/compare_etkdg_quality_runs.py`. Both ignored source probes, the finite-difference preflight and nine ETK numerical-contract tests passed; the fused diagnostic emits an unused-function warning. Measurements cover one macOS arm64 host, not Linux arm64, broad parity, performance or experimental conformer quality.
