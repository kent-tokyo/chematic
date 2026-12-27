# chematic-regulatory

Offline chemical regulatory **list screening**. The first edition covers
Japan's Chemical Release and Transfer Register / SDS law (化管法), using
the NITE-CHRIP list of confirmed substance associations. It does not determine
whether a product or business has a legal obligation.

## Rust

```rust
use chematic_regulatory::{Catalog, Identifier, Status};

let catalog = Catalog::japan()?; // parsed/indexed once; no network code
let result = catalog.lookup(
    &Identifier::Cas("71-43-2".into()), "JP", &"2026-12-27".parse()?
)?;
assert_eq!(result.status, Status::NeedsReview);
assert_eq!(result.matches[0].designations[0].management_number, "400");
# Ok::<(), Box<dyn std::error::Error>>(())
```

The optional facade feature is `chematic = { version = "1.3", features =
["regulatory"] }`, exposing `chematic::regulatory`. No network feature is
enabled. The crate also compiles for `wasm32-unknown-unknown`; there is no JS
wrapper in this first phase.

## Python

```python
from chematic import regulatory

result = regulatory.lookup(cas="71-43-2", jurisdiction="JP", as_of="2026-12-27")
print(result.cas)                         # 71-43-2
print(result.status)                      # needs_review
print(result.regulations[0]["category"])  # specified_class_i
print(result.sources[0]["sha256"])

results = regulatory.lookup_many(
    [{"cas": "71-43-2"}, {"name": "ベンゼン"}, {"cas": "invalid"}],
    as_of="2026-12-27",
)
assert isinstance(results[2], regulatory.LookupError)
```

`name` searches the Japanese source names and legal designation names.
`ベンゼン` has multiple candidates, including an isotopically labelled
substance; `result.cas` is `None` when the candidates do not have one common
CAS. All candidates remain in `result.matches`. Width, hyphen and whitespace
normalization reuse `chematic-resolver`; English aliases, CJK dictionary
identity inference, fuzzy names, salts and hydrates are not inferred. Resolve
identity separately and inspect ambiguity before using a CAS query.

## CLI

```sh
chematic regulatory --cas 71-43-2 --as-of 2026-12-27
chematic regulatory --name ベンゼン --as-of 2026-12-27
chematic regulatory --input master.jsonl --as-of 2026-12-27 > screened.jsonl
```

Input JSONL contains one `{"cas":"71-43-2"}` or `{"name":"ベンゼン"}`
object per line. Output contains the physical `line` and either `result` or
`error`, preserving order and malformed records. Batch input streams with a
1 MiB line limit; single-query failures return a nonzero exit status.
Batch record failures are explicit in the output, and do not stop other rows.

## Meaning and limits

| Status | Meaning |
|---|---|
| `needs_review` | At least one source-list association; product applicability is unresolved. |
| `insufficient_information` | No hit, unsupported jurisdiction, or date outside this snapshot's period. |
| `applicable`, `not_applicable` | Reserved for future reviewed application rules; never emitted by list screening. |

The NITE source explicitly warns that absence from the list does **not**
establish non-applicability. CAS is an index, not a legal-scope guarantee.
All reported categories, management numbers, ordinance numbers, legal names
and notes remain attached to their source substance. Groups, salts, hydrates,
isomers, element conversion, concentration thresholds, product exclusions,
aggregate concentrations and business-specific requirements need review.
No automatic GHS, toxicology, measured properties or predicted hazards are
created by this API. Category I/II is a legal designation, not GHS severity.

The bundled list edition is effective from **2023-04-01**, retrieved on
**2026-12-27**. `as_of` selects only this list edition's declared period; it
does not reconstruct what NITE knew on an earlier day or prove the complete
amendment history of an individual substance. Dates before 2023-04-01 or after
2026-12-27 return `outside_snapshot_period`. There is no implicit clock or
automatic refresh. Archive and explicitly load older snapshots when needed:
`Catalog::from_json`, Python `Catalog(snapshot_json)`, CLI `--snapshot file`.
Only the JP 化管法 schema is accepted in this first implementation.

## Source, terms and reproducibility

Source: **NITE-CHRIP, 化管法対象物質リスト（確認済みCAS登録番号収載）**,
linked from https://www.nite.go.jp/chem/prtr/msds/msmate.html .
The list is based on the amendment promulgated 2021-10-20, effective
2023-04-01. The source workbook is retained in `data/` with SHA-256
`4068d8e568a6da3c7a9af35ad5821851298af6be105cfea65d011fbfa422ec8b`.
It contains **10,904 CHRIP substance rows**, not 10,904 distinct statutory
designations. Some rows have multiple designations or no confirmed CAS.

This is **edited by chematic, not created or endorsed by NITE**: rows are
converted to JSON, multiline designation columns aligned, identical
associations deduplicated and `-` CAS cells converted to null. The source
names and condition notes are retained. NITE's Excel terms permit copying,
commercial use and adaptation with source attribution and disclosure of edits;
they disclaim accuracy and liability. These data terms apply to the source
and derived data separately from the MIT/Apache code license. CAS RN is a
registered trademark of the American Chemical Society.

Each result includes snapshot ID, effective period, source URLs, retrieval
date, source hash, attribution, transformation and original workbook row.
The hash identifies the retrieved artifact; it is not a guarantee of legal
currency. The runtime validates the JSON schema, dates, identifiers and
provenance fields, but a caller-supplied snapshot is trusted local data, not
authenticated by NITE.

Maintainer update procedure (network access occurs only at the first step):

1. Manually download the Excel linked on the NITE page. Review its terms,
   source edition, applicable period and the relevant official amendment.
2. Save the original workbook as a new dated file; do not overwrite history.
3. Install `openpyxl==3.1.2` in a maintainer environment and run:

   ```sh
   python3 scripts/generators/import_jp_regulatory.py new.xlsx \
     --retrieved-on YYYY-MM-DD --output candidate.json \
     --previous crates/chematic-regulatory/data/jp-kakanho.json
   ```

4. Review additions, removals, changed associations and dates. The importer
   rejects unfamiliar headers, categories, invalid CAS and misaligned
   multiline fields rather than guessing. A new legal edition requires a
   reviewed schema/importer change; changing only the retrieval date does not
   establish an amendment history.
5. Replace the bundled JSON only through a reviewed PR, retain the raw workbook,
   and update boundary/source tests. Verify regeneration against the archive.

Official legal and scope references:

- NITE source and Excel terms: https://www.nite.go.jp/chem/prtr/msds/msmate.html
- Enforcement Order: https://laws.e-gov.go.jp/law/412CO0000000138
- METI SDS Q&A: https://www.meti.go.jp/policy/chemical_management/law/qa/3.html

## Subsequent phases

This PR implements the independent crate, provenance/version foundation and
the Japanese 化管法 source-list screen (phases 1–2). Reviewed application rules
and additional legal editions, 安衛法・毒劇法・化審法, GHS normalization,
structured SDS I/O, mixture/scope rules and foreign jurisdictions are later
phases. An SDS authoring/management application remains a separate project.
