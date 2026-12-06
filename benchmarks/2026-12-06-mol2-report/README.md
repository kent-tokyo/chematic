# MOL2 report coverage on the exposed 400-row set

On a local macOS arm64 CPython 3.13 debug wheel built from this source change,
`mol2_report_coverage.py` compared report fields against the 400-row diagnostic
from PR #1654. That diagnostic was produced with published npm 1.3.0 WASM and
RDKit 2026.09.3. The local Python writer's output was also read by RDKit and
its canonical isomeric SMILES matched the published WASM read-back result for
all 400 cases. Text outputs were byte-identical in only 54 cases, so the
read-back comparison does not assert byte identity.

Of the 32 rows classified as having an added atom stereo tag, all 32 had at
least one flat unconfigured four-neighbor S/P risk. Of 73 rows classified as
losing an atom stereo tag, all 73 had at least one configured atom in the
source report. There were 35 risk rows total. The remaining three were the
phosphorus explicit-hydrogen cases with nonisomeric representation differences.
These counts overlap and describe row-level warnings, not atom-by-atom matches.
They do not measure false negatives across arbitrary molecules, confirm whether
any given atom is chemically stereogenic, or show that conversion preserved it.

To reproduce, use the 400-row `report.json` produced by #1654 and run:

```sh
python scripts/validation/mol2_report_coverage.py /path/to/report.json \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi
```

The source corpus SHA-256 is
`f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
This is exposed development data and a local source build, not a release-wheel
or independent-holdout validation.
