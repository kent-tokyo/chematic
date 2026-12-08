# Pre-registered unseen set: USPTO-50k reaction templates vs RDKit (v1)

Written before the run; the workflow
`.github/workflows/uspto-template-rdkit-holdout.yml` runs once when this
file is pushed.

## Data

- `USPTO_50k_MHN_prepro.csv.gz` from ml-jku/mhn-react at commit
  `a3e0cc6fe3b8715f2e9b91352a0b66893b4aa560`, SHA-256
  `be7a15e61a8c22cd2bf48be8ce710bbe98843a60a8cf7b3d2d1b667768253c23`
  (fetched in CI, not vendored). 50,016 reactions with rdchiral-style
  retro templates, split train / valid / test.
- Development used only the `train` split (40,008 rows,
  [dev-train.json](dev-train.json)). The `test` split (5,007 rows) has not
  been run by chematic or this harness before this protocol.
- Reserve: the `valid` split (5,001 rows, also unseen) is used only if v1
  fails and a fix is made, under a new protocol file.

## Method

`scripts/validation/uspto_template_rdkit_parity.py --split test` with the
defaults (`--cross 5 --seed 20261208`, lanes `retro_self`, `retro_cross`,
`forward_self`), on the wheel built from the pushed commit, against
`rdkit==2026.9.3` from PyPI on `ubuntu-latest`, Python 3.12.

## Pass criterion

Zero `differ` and zero `chematic_refused` in every lane. Outcomes
`exact`, `both_none_refused` (RDKit has no sanitizable product and chematic
gives a typed refusal) and `rdkit_reactant_order_dependent` (RDKit's own
answer changes with the order of its reactant templates, RDKit #9691,
decided mechanically by the harness) do not count against it. Rows the
harness skips (template slot count differs from the reactant count) are
reported, not scored.

The result, pass or fail, is recorded in this directory's README.
