# Checked MOL2 conversion: ordinary vs checked read-back in RDKit

`convert_to_mol2_checked` reads every record back before returning it and
names the format (`mol2` or `mol`), the method (`plain_mol2`, `mol2_3d`,
`mol_v2000`) and the reason earlier steps were rejected. This record compares
it with the ordinary `convert(smiles, "smi", "mol2")` on the same inputs; both
are read back by RDKit 2026.09.3 (`MolFromMol2Block` / `MolFromMolBlock`) and
compared on canonical isomeric SMILES with the input.

## Development set (exposed)

Rows 0-399 of `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`
(the evaluator's 400-row MOL2 set), local source build (Linux x86-64,
CPython 3.13, release profile), seed 42, two attempts, four workers.

| | Ordinary MOL2 | Checked |
| --- | ---: | ---: |
| RDKit read-back exact | 307 / 400 | **400 / 400** |
| Output is MOL2 | 400 | 364 (307 plain + 57 3D) |
| Output is V2000 MOL | 0 | 36 |
| Refused / errors / timeouts | 0 | 0 |

The in-process verdict on the ordinary MOL2 (`plain_mol2_preserved`) matched
RDKit's own read-back on all 400 rows (0 false accepts, 0 false rejects). Of
the 36 V2000 records, 35 followed a 3D MOL2 identity mismatch (typically an
extra stereocentre perceived from 3D) and one an embedding failure. The
earlier SMILES-only `smiles_to_mol2_or_mol_checked` returned MOL2 for 266 of
the same 400 rows; keeping the verified ordinary MOL2 first raises that to 364.
`dev400.json` has every row.

```sh
python scripts/validation/mol2_checked_convert_differential.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/dev400.json --count 400
```

## Unseen set

Pre-registered in [PROTOCOL.md](PROTOCOL.md) (PDB components first released
2023-01..06), run once by `.github/workflows/mol2-checked-convert-holdout.yml`
([run 48058997383](https://github.com/kent-tokyo/chematic/actions/runs/48058997383),
commit 116bd301, ubuntu-latest, CPython 3.12, RDKit 2026.9.3). The fetch kept
1,243 components (15 unparsed, 17 with other elements skipped).

| | Ordinary MOL2 | Checked |
| --- | ---: | ---: |
| RDKit read-back exact | 521 / 1,243 (41.9%) | **1,243 / 1,243** |
| Output is MOL2 (adoption) | 1,243 | 1,180 (94.9%: 521 plain + 659 3D) |
| Output is V2000 MOL | 0 | 63 (5.1%) |
| Refused / errors / timeouts | 0 | 0 |

In-process plain verdict vs RDKit: 0 false accepts, 0 false rejects.
**Pass condition met** (0 returned-not-exact, 0 false accepts, 0 worker
errors). PDB components carry far more specified stereo than the drug-like
development rows, so the ordinary 2D MOL2 loses identity on 58% of them; the
checked conversion flags each of those (`plain_mol2_preserved: false`) and
still returns MOL2 for most. The per-row JSON is the workflow artifact
`mol2-checked-convert-holdout` (90-day retention). The window 2023-01..06 is
now consumed.
