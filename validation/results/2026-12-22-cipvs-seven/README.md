# Seven CIPVS cases across conversion paths

This comparison examines VS138, VS191, VS249, VS254, VS270, VS275 and VS293,
the seven cases prioritized in the 1.3.11 plan. Each was generated in two
atom orders and graded on the 12 paths in `runner.PATHS`. The toolkit-free
referee pins and verifies the source suite hashes listed in
`../2026-12-21-coupled-stereo/README.md`. This is development data, not an
independent holdout.

The baseline was the macOS arm64 CPython 3.13 wheel downloaded from the
v1.3.10 GitHub Actions release workflow; it was not freshly downloaded from
PyPI. The candidate was a local debug wheel built from commit
`ee44590da9bd3e9f43679f13a2c21374f24fc706`. Wheel hashes, platform and
per-path counts are in `summary.json`; the per-condition rows are in
`release.jsonl` and `candidate.jsonl`. This is a correctness comparison,
not a performance comparison.

Both builds produced the same **outcome classification** for all 168
conditions: 84 correct, 55 stereo loss and 29 excluded inputs. There were no
timeouts, flips, false assignments or constitution changes. The excluded
conditions are not successes: the generator could not construct a matching
input for those paths and atom orders. The 55 losses split by path are:

| Path | Losses |
|---|---:|
| SMILES to MOL, V3000 or CDXML | 8 each |
| CDXML to MOL | 7 |
| MOL, V3000 or CDXML to SMILES | 6 each |
| MOL to V3000 or V3000 to MOL | 3 each |

No loss occurred on the 3D MOL-to-SMILES path for these seven inputs in this
generated matrix. This does not contradict losses on other cases or prove
the broader 3D path complete. These path categories do not yet identify the
underlying chemical causes.

To reproduce one case for a wheel extracted into `/path/to/wheel`:

```sh
PYTHONPATH=/path/to/wheel python3 scripts/validation/isomer_truth/probe_cipvs.py \
  /path/to/cipvs --ids VS254 --all-paths > vs254.jsonl
```

Run each ID in a separate process with a 90-second deadline; retain partial
rows and mark a timed-out process rather than treating its missing rows as
success. All 14 processes in this comparison completed within that limit.
