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
