# Cleanup: refresh of 47 exposed residuals

On 2026-12-09 JST, the 47 previously exposed rows in
`rdkit-cleanup-v1.2.2-source-stress-2026-11-21.json` were rechecked with a
local CPython 3.13.6 macOS arm64 wheel built from source candidate
`31b771e4` (based on `24bb2930`, plus the trajectory Python binding). This is
not the published v1.3.3 wheel. RDKit was 2025.09.3; the historical audit used
RDKit 2026.09.1. The table is not a same-condition before/after comparison.
Wheel, loaded extension and corpus hashes are recorded in `results.json`.

| Result | Rows |
| --- | ---: |
| Different after reparsing and RDKit sanitization | 44 |
| Cannot compare that way because RDKit's own Cleanup SMILES cannot be reparsed | 3 |
| Exact SMILES or equality after reparsing | 0 |
| Input/operation errors | 0 |

For the 44 differences the existing heuristic classifier assigns 30 to metal
disconnection policy, 2 to metal charge assignment and 12 to acid/base
reionization. These are broad triage labels, not independently adjudicated
causes, correctness judgments, or proof that the rows share one root cause.
The remaining three have reparsable chematic output but non-reparsable RDKit
Cleanup output on this RDKit version; no graph-equivalence result is asserted
for them. An additional in-memory audit (below) compares atom and bond data for all
47 rows. All inputs were previously exposed, so this is not a holdout or a
population accuracy estimate.

To repeat with this exact local wheel and RDKit 2025.09.3, install the wheel in
an isolated location and set `PYTHONPATH` to it, then run:

```sh
python3 scripts/validation/refresh_cleanup47.py --wheel /path/to/chematic.whl --output /tmp/cleanup47.json
```

The script checks that the loaded native extension matches the wheel's bytes.
Different Python versions, builds or comparator versions need a separately
identified run; the hashes in the JSON identify this observation.

## In-memory follow-up

`in-memory.json` uses the existing atom/connectivity audit against the same
wheel and RDKit. It verifies installed package files against the wheel except
for cached Python bytecode, which pip may regenerate. The loaded extension is
verified in both runs. The audit compares atom element, charge and attached H
and connectivity by graph isomorphism; where these agree it also compares
isotope and bond order after a MOL conversion, then sanitizes the RDKit
in-memory result. It records separately whether the original input-to-output
formula changes.

- 15 rows have matching tested graphs and matching SMILES after sanitizing the
  RDKit in-memory result. All 15 were among the 44 serialization differences
  above; this is evidence of a representation difference under this method.
- 32 rows enter the audit's `chemical_difference` category, including all
  three non-reparsable RDKit outputs. That category includes formula changes
  and graph differences and does not determine which behavior is correct.
  Independent adjudication of those rows remains open.

The counts come from different methods and should not be added to the first
table. Neither method proves equality of every stereo or radical property.
Reproduce the in-memory run in the same environment with:

```sh
python3 scripts/validation/audit_cleanup_regressions.py \
  --wheel /path/to/chematic.whl --candidate-commit 31b771e4 \
  --chematic-version 1.3.3 --rdkit-version 2025.09.3 --skip-wheel-pyc \
  --output /tmp/cleanup47-in-memory.json
```

## Post-hoc tautomer-key check

For the 32 in-memory `chemical_difference` rows, `tautomer-keys.json` compares
the reparsed output SMILES using the default RDKit 2025.09.3 canonical tautomer
rules. The canonical keys differed for all 29 pairs that RDKit could parse;
the remaining three could not be compared because RDKit could not reparse its
own output. No comparison raised an enumerator error. The script, two input
records and RDKit version are identified by hashes in the result.

This is a limited post-hoc triage result. Different canonical tautomer keys do
not prove that two structures cannot be related by any tautomeric, resonance,
metal-coordination, or other chemical transformation, nor do they adjudicate
which Cleanup output is correct. In particular, the rules may be incomplete
for these structures. The original 32 rows remain open for independent review.

```sh
python3 scripts/validation/audit_cleanup_tautomer_keys.py \
  --output /tmp/cleanup-tautomer-keys.json
cmp /tmp/cleanup-tautomer-keys.json \
  validation/results/cleanup47-rdkit-2025-2026-12-09/tautomer-keys.json
```
