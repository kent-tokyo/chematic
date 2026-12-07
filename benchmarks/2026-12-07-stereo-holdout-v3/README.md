# Stereochemistry vs RDKit on a second unseen PDB set: result (2026-12-07)

Run of the [pre-registered protocol](PROTOCOL.md): workflow run
[47826601766](https://github.com/kent-tokyo/chematic/actions/runs/47826601766),
chematic built from main `a083410f`, RDKit 2026.9.3, Linux x86-64 GitHub runner.
Set: 1,201 CCD stereo SMILES of components first released 2026-01-01 to
2026-05-31 (1,213 candidates; 10 element and 2 unparsed skips; 1,723 earlier
components excluded), fetched at run time. Files: [`stereo-set.json`](stereo-set.json),
[`stereo-result.json`](stereo-result.json).

## Result against the pass condition: met

| Corpus | Lane | Compared | Differing molecules |
|---|---|---:|---:|
| components | cip (accurate) | 557 | 0 |
| components | chiral_centers | 1,201 | 0 |
| components | smiles | 557 | 0 |
| components | isomer_count | 1,201 | 0 |
| components | isomers | 1,201 | 0 (no `mismatch`, no non-canonical spelling) |
| stereoisomers (≤3 each) | cip, chiral_centers, smiles, isomer_count, isomers | 150–151 | 0 |
| enhanced stereo (CXSMILES) | cx_smiles, isomer_count, isomers | 122 | 0 |
| components | cip_legacy (deprecated, excluded from the condition) | 557 | 42 |
| stereoisomers | cip_legacy (excluded) | 150 | 99 |

The excluded `cip_legacy` lane is the deprecated old engine (#1724); its
differences are listed in `stereo-result.json`.

## Limits

The condition was revised after seeing holdout v2 and before this set was
fetched (see PROTOCOL.md). Holdout v2 itself, read literally, did not pass.
One RDKit version and one platform; 1,201 components is a small sample.
