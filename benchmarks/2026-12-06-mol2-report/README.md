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

## Additional unconfigured-stereo risk fields

The report now lists `unconfigured_potential_stereo_atoms` (source atom indices)
using the existing potential-tetrahedral-center detector and gives
`unconfigured_potential_ez_count` using the existing E/Z completeness detector.
Readers can infer these unspecified configurations from MOL2 coordinates. The
fields are advisory: a potential center is not necessarily assigned by a reader,
and an empty list or zero count is not a guarantee that no stereo will be added.
The E/Z detector returns a count, not bond indices; neither detector covers all
stereo types or all structures. These fields do not change the MOL2 output.

An exposed follow-up used the 882 formally charged molecules in the Open Babel
comparison recorded in PR #1664. A local macOS arm64 Rust debug build converted
all 882 source SMILES with the report API. The reference read-back came from
Open Babel 3.2.1, canonicalized and compared with RDKit 2026.09.3. Among 249 rows
whose Open Babel output matched the source as a chirality-aware substructure
but not vice versa, at least one new candidate field was set on 245 rows. The
fields missed four rows (6704, 8772, 9091, 9885). Five of 614 rows whose full
canonical SMILES already matched also received a candidate warning. These are
row-level signals, not atom-by-atom attribution, and the reference was exposed
during development. No isotope labels occurred in these 882 source or output
SMILES. The other 19 rows were incompatible with the source stereo in the
opposite matching direction; all 19 had at least one configured source atom
flagged by the pre-existing report field. A candidate warning does not prove
that the identified atom or bond caused a mismatch.

`openbabel-882-reference.json.gz`, `openbabel-882-risks.jsonl.gz` and
`openbabel-882-risk-summary.json.gz` retain the input comparison, full source
reports and row-level analysis. The reference SHA-256 is
`ce9da3d218200c42946c02e5b53f5715cb7e2c79d65e7849ba269bf2e78783fc`;
the uncompressed risk reports SHA-256 is
`ce30dbb5894a9d51960886d3ac5eebe013cec6ff70e8aeb4d57cf273ff7f37ca`.
The Rust example binary SHA-256 was
`4367bc1107a23101af9e9ef2b530640c82108a96d87bc585e4a139535604cd6f`;
it was built with rustc 1.100.0, before a formatting-only change to the source.
No new Python wheel or WASM build was produced for these two fields; their
binding tests are included for CI.

To reproduce with RDKit 2026.09.3:

```sh
python scripts/validation/mol2_report_openbabel_risk.py prepare \
  benchmarks/2026-12-06-mol2-report/openbabel-882-reference.json.gz /tmp/risk-input.tsv
cargo run -q -p chematic-mol --example mol2_risk_candidates \
  < /tmp/risk-input.tsv > /tmp/risk-reports.jsonl
python scripts/validation/mol2_report_openbabel_risk.py compare \
  benchmarks/2026-12-06-mol2-report/openbabel-882-reference.json.gz /tmp/risk-summary.json \
  --reports /tmp/risk-reports.jsonl
```

## RDKit-style enumeration ambiguity

The additional `rdkit_style_multiple_stereo_assignments` field reports whether
the existing RDKit-compatible default stereoisomer flipper model finds more
than one assignment. It returns `null` if the model cannot process the source
or the count overflows; `false` is not a proof that no reader can add stereo.
It is a molecule-level flag, does not identify atoms or bonds, can include
stereo-group ambiguity and may warn even when a particular reader preserves
the source.

On the same 882 exposed cases, the pre-existing Python binding for that exact
enumeration-count function reported multiple assignments for all 249 rows
in the additional-stereo category, including the four missed by the earlier
candidate fields. It also flagged 12 of the 614 exact read-backs, versus five
with the earlier fields. It could evaluate all 882 cases. All 19 rows in the
source-stereo-incompatible category remained covered by the existing
configured-atom report; four also had the enumeration flag. These are
row-level observations about a development set, not sensitivity estimates or
proof that each flagged assignment corresponds to a reader-added tag.

`openbabel-882-rdkit-ambiguity.json.gz` records each enumeration result and
the previous fields' category. This run used the unpublished local CPython
3.13 source debug wheel from PR #1658, SHA-256
`44122bac0d01c4ee02b5d08b254054a1137034fc011d2d2ec1b3eea6f9bfc854`,
whose enumeration, stereo-perception and SMILES parsing sources match this
branch. It tested the existing counting function; it did not exercise the new
report field through a rebuilt Python or WASM binding. The uncompressed result
SHA-256 is `27399d6375e9a00eaa3a784fdc637ab3f085c1ca73e4e7693534da96e2d8e32d`.
The source-build Python APIs also demonstrated the `null` boundary separately:
the hub can export `[C]#[C]#[C]`, while the RDKit-style enumeration model
rejects its explicit valence. Tests assert that the report represents this as
unknown rather than `false`; those new report tests still require CI.

```sh
python scripts/validation/mol2_report_rdkit_ambiguity.py \
  benchmarks/2026-12-06-mol2-report/openbabel-882-reference.json.gz \
  benchmarks/2026-12-06-mol2-report/openbabel-882-risk-summary.json.gz \
  /tmp/rdkit-ambiguity.json
```
