# Python migration comparison, chematic 1.2.11 and RDKit 2026.9.3

On 2026-12-01 the installed CPython 3.12 macOS arm64 packages were compared
on `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`, SHA-256
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
The installed native extensions matched those extracted from the published
PyPI wheels. The chematic wheel SHA-256 was
`5bd00513add9bb4686f52a025518be8738a04e3e04b00e5c9e12f999c7ebbc08`;
the RDKit wheel SHA-256 was
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.
The host was a macOS arm64 machine. Results are from one run.

| Operation | Inputs | Matches | Differences | Errors |
|---|---:|---:|---:|---:|
| Ten SMARTS Boolean matches per molecule | 10,000 molecules | 10,000 | 0 | 0 |
| Morgan radius 2, 2048 bits, no chirality | 10,000 molecules | 10,000 | 0 | 0 |
| RDKit-profile canonical tautomer | 10,000 molecules | 9,997 | 3 | 0 |
| Native canonical tautomer | 10,000 molecules | 7,788 | 2,212 | 0 |

The tautomer comparison uses RDKit canonical SMILES to compare selected
structures. The full corpus was parsed by both packages. The script and
three differing rows are in `scripts/validation/compare_migration_workflow.py`
and `validation/results/migration-v1211-rdkit-2026-12-01/workflow.json`.
These exposed inputs and fixed options are not an independent holdout.

The existing `bench_published_smarts_set.py` compared 946 SMARTS shipped in
the RDKit wheel against the first 3,000 corpus molecules. Both packages
returned the same 22,415 molecule/pattern pairs, with zero parse failures,
missing pairs, or extra pairs. Results and host details are in
`validation/results/migration-v1211-rdkit-2026-12-01/smarts.json`.

For each of the three tautomer differences, RDKit 2026.9.3 `Canonicalize`
selected a different structure from its own `PickCanonical(Enumerate(m))`.
For `N=C1NC(=O)CS1`, the five enumerated candidates and their default
`ScoreTautomer` scores agree with chematic. The input does not match the
`[c]~[N]` connectivity prefilter used by RDKit 2026.9.3's optimized
canonicalization scorer, although one enumerated candidate matches the
scoring term `[c]=!@[N]`. Chematic's documented profile targets RDKit
2026.03.1, so this comparison does not establish a regression in that
profile. The two related thiazole cases share this observed difference;
the cause of the third row requires separate investigation. For that row,
both packages enumerate the same 27 canonical-SMILES candidates, and
chematic's selection equals RDKit's `PickCanonical`. The common mechanism
has not been established across distinct scaffolds, so the existing
2026.03.1-compatible algorithm was retained.

Reproduce the workflow comparison with both packages installed in the same
environment:

```sh
python scripts/validation/compare_migration_workflow.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi 10000 > workflow.json
```
