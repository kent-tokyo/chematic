# Retrying unfinished quality-search conformers

The quality profile may return unfinished MMFF conformers even when it has found a converged minimum. The optional retry continues a bounded number of unfinished candidates, in ascending energy order, for a caller-specified number of MMFF iterations. A retry is retained only with a non-error status, finite energy no greater than both the previously reported energy and the starting energy recomputed in the retry field, and declared stereo evaluable and satisfied. The reported energy is evaluated at the returned position. An improved retry that still has status 1 remains status 1. Output order is unchanged, and unchanged original candidates have not passed this additional stereo gate. Zero retry count or iteration budget preserves the original result.

## Development comparison

The [probe](../scripts/benchmarks/quality_retry_development.py) compared the candidate wheel with itself at zero retry budget versus retrying up to four candidates for 400 further iterations. It uses 31 existing Prime development result records, seed 42, four requested outputs and 200 initial MMFF steps. Nine records had no RDKit-assigned tetrahedral CIP or E/Z label and were excluded; all 22 other inputs completed, yielding 88 conformers in each arm. RDKit atom order, element and bond order were checked against chematic before comparing assigned CIP and E/Z stereo. The serial zero-budget run preceded the retry run on each input, with one timing sample each and `RAYON_NUM_THREADS=1`.

| Measurement | Before | With retry |
| --- | ---: | ---: |
| Status 0 / status 1 | 36 / 52 | 69 / 19 |
| Checked stereo mismatches or unassigned labels | 0 | 0 |

All 52 initially unfinished conformers were changed; the 19 still unfinished retain status 1. No output energy increased by more than 1e-8 kcal/mol, and each candidate's reported energy matched a fresh chematic MMFF evaluation to the recorded precision. RDKit 2026.09.3 independently scored the same coordinates: the maximum absolute chematic–RDKit MMFF energy difference was 3.13e-13 kcal/mol before and 1.71e-13 afterwards. All 36 before and all 69 after conformers with status 0 had a maximum absolute RDKit gradient component at most 0.01 kcal/mol/Å; the maximum was 0.00360 in both arms. This is a check at these coordinates, not evidence of a global minimum. The median per-molecule retry/zero-budget time ratio was 1.07, with range 1.00–1.35. These are single serial timings and not a speed guarantee. [Per-record data](2026-12-05-quality-retry/prime-development.json) includes each status, energy, stereo check, exclusion and the extension, script and corpus hashes.

The locally built macOS arm64 CPython 3.12.13 candidate wheel had SHA-256 `485798b07665a6630a742b9e1abc872ace2f058cadfe1511eb22c7a7f98ec843`; it is not a published release. It was built from the candidate runtime before a subsequent documentation-only wording change. RDKit was 2026.09.3. Reproduce from the repository root with the candidate wheel and RDKit installed:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/quality_retry_development.py --output result.json
```

This is exposed development data, not a holdout. Status 0 is the optimizer's convergence flag, not independent proof of a physical minimum. The comparison does not establish RMSD, conformer diversity, general stereochemical safety, performance on other platforms or published-wheel parity. It does not address the existing default-pool torsion threshold failure.
