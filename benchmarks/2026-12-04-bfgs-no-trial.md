# Energy when BFGS stops before a trial

BFGS can stop before evaluating a trial point if the initial direction is nonzero but below the position-scaled movement threshold. The previous implementation initialized the trial energy to zero and incorrectly cached that placeholder as the energy of the unchanged position. This affects the reported MMFF and UFF minimization energy, including the prepared-field and time-limited paths. The change retains the energy evaluated at that position before the search. When a trial was evaluated and rejected, the separate stale-distance-cache behavior remains unchanged.

The [Python regression](../crates/chematic-py/tests/test_bfgs_no_trial_energy.py) uses two near-stationary formic-acid geometries; the initial conformer came from the existing fixed corpus and was refined using SciPy 1.17.1 and RDKit 2025.09.3. The reference comparison below uses RDKit 2026.9.3 and the published chematic 1.2.13 wheel on macOS arm64, CPython 3.12.13. Both optimizers return status 0 with unchanged coordinates. Energy is in kcal/mol.

| Force field | Direct energy | Published chematic return | RDKit return |
|---|---:|---:|---:|
| MMFF94 | -25.5748658061 | 0.0 | -25.5748658061 |
| UFF | 0.3122115681 | 0.0 | 0.3122115681 |

Both tests fail against the published wheel and the previous source wheel from #1500. They exercise the direct, prepared-field and time-limited Python APIs against the candidate. A separate Rust regression counts evaluations and verifies that the initial energy is retained when the line search performs no trial, while the existing rejected-trial test guards the stale-cache path. These are specific near-stationary examples, not a general force-field accuracy or ETKDG coordinate-parity result.

As a separate ETKDGv3 check, both source wheels matched the published RDKit wheel's seed-42 coordinates within 0.01 Å (without alignment) on 206/492 molecules in the seed-7, 500-row sample, with no arm errors. [Aggregate results](2026-12-04-bfgs-no-trial-etkdg.json) do not show whether the individual matches changed. This fix does not improve that aggregate parity result. The previous source wheel SHA-256 is `788ebe2b00b1939d22db21275fc77a3cec4293df476c6a6b4f70e14a323d8cc0`; the candidate source wheel SHA-256 is `2fd0305aa0ab125d6e975b73ebb58035fa550afe2b9fde28f3a101d832ca0339`. They report version 1.2.13 but are local builds, not published wheels.

```sh
python scripts/benchmarks/bench_etkdg_seed_parity.py --set druglike --sample 500 \
  --rdkit /path/to/rdkit-site --arm prior=/path/to/prior-site \
  --arm fixed=/path/to/fixed-site --output parity.json
```
