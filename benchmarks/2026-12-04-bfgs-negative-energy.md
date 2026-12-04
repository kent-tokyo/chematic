# BFGS convergence with negative energies

RDKit 2026.09.3 uses `max(abs(function_value) * gradient_scale, 1)` for its BFGS relative-gradient convergence denominator. The preceding chematic implementation omitted the absolute value, so all negative energies used a denominator of 1. This change aligns the convergence test and the reported initial gradient diagnostic with [RDKit's tagged optimizer](https://github.com/rdkit/rdkit/blob/2b54009e0b381fa12447402412dd0701d16f8138/Code/Numerics/Optimizer/BFGSOpt.h). For negative energies this can cause earlier convergence and change returned coordinates, energy, iteration count and adaptive retry decisions. A negative energy alone does not imply that one resulting geometry is better.

The regression test uses a quadratic with a negative constant offset and checks the initial diagnostic and a one-step convergence decision. It fails before the change and passes afterwards. The force-field library tests and MMFF minimization contract tests passed.

## Published-wheel comparison on macOS arm64

The [per-case result](2026-12-04-bfgs-negative-energy.json) compares published chematic 1.2.13, a local source wheel with this change, and published RDKit 2026.9.3. CPython 3.12.13 sampled 500 rows from the pinned 10k corpus with seed 7. RDKit used ETKDGv3 with seed 42 to create one shared starting geometry per molecule. After exclusions for parsing, fragments, embedding and missing parameters, all three optimized the same coordinates for 479 molecules with MMFF94, up to 200 iterations and force tolerance 1e-4. Initial energies agreed within 1e-8 kcal/mol on all 479. Reference final energies were negative on 120 molecules.

| Measure | Published 1.2.13 | Source candidate |
|---|---:|---:|
| Optimizations completed without exception | 479/479 | 479/479 |
| Status agrees with RDKit | 477/479 | 479/479 |
| Final energy difference below 1e-4 kcal/mol | 472/479 | 472/479 |
| Largest unaligned coordinate difference below 0.01 Å | 474/479 | 474/479 |
| Maximum final energy difference, absolute | <0.0401 kcal/mol | <0.0401 kcal/mol |

For sampled rows 66 and 332, the published wheel reached the iteration limit while RDKit and the candidate reported convergence. Their candidate energy and coordinate deviations were below 1.4e-11 kcal/mol and 1e-8 Å respectively. Across all cases, 43 final energies changed by more than 1e-12 kcal/mol, and all 43 moved closer to the RDKit result by that threshold. These observations hold for the fixed corpus and host. They are not an independent measure of conformer quality or a guarantee for other platforms.

A separate seeded ETKDG comparison using `bench_etkdg_seed_parity.py` on the same 500-row sample returned 206/492 coordinate matches within 0.01 Å for both the published and candidate wheels. This change does not resolve the macOS ETKDG parity gap.

The reference corpus SHA-256, interpreter and wheel hashes appear in the JSON. The candidate wheel reports version 1.2.13 because it was locally built from the source candidate; it is not the published 1.2.13 artifact. Reproduce with installed/extracted site-package paths:

```sh
python scripts/benchmarks/mmff_bfgs_wheel_differential.py --rdkit /path/to/rdkit-site \
  --arm published=/path/to/published-site --arm fixed=/path/to/candidate-site --output mmff.json
```

## First-step and per-term gradient comparison

The [per-case data](2026-12-04-mmff-first-step.json) uses the same sample and RDKit-generated starting coordinates as above, with RDKit 2026.9.3 and the locally built candidate wheel, on macOS arm64. The candidate wheel was built from commit `7883331873aa416ce846ac5cca875ed9530ab8d4` before the subsequent behavior-preserving refactor; its SHA-256 is `788ebe2b00b1939d22db21275fc77a3cec4293df476c6a6b4f70e14a323d8cc0`. The published RDKit wheel SHA-256 is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

All 479 included molecules completed without exceptions. The first minimization step returned the same status for all 479; the largest unaligned coordinate difference was 2.45e-10 Å, with all 479 below 1e-8 Å. The full initial gradient differed by less than 1e-8 in its largest component for 452/479 molecules. Isolating each MMFF term at the same starting coordinates gives:

| Term | Molecules with a component difference > 1e-8 | Maximum component difference |
|---|---:|---:|
| Bond | 0 | 4.84e-13 |
| Angle | 2 | 1.59e-6 |
| Stretch-bend | 2 | 9.67e-8 |
| Out-of-plane | 2 | 6.73e-8 |
| Torsion | 25 | 6.34e-6 |
| van der Waals | 0 | 9.95e-14 |
| Electrostatic | 0 | 2.14e-14 |

These are component differences in kcal/mol/Å, and the rows can overlap. The first-step result does not establish agreement in later optimization steps or show that these force-field differences cause the separate ETKDG wheel discrepancy. Reproduce using the same wheel environments and corpus:

```sh
python scripts/benchmarks/mmff_first_step_differential.py --rdkit /path/to/rdkit-site \
  --chematic /path/to/candidate-site --output mmff-first-step.json
```
