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
| `insufficient_information` | No hit, unsupported jurisdiction, or date before this snapshot's period. |
| `applicable`, `not_applicable` | Available through reviewed mixture rules; never emitted by list screening. |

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
amendment history of an individual substance. Dates before 2023-04-01 return
`outside_snapshot_period` and nothing else. Dates after 2026-12-27 are answered
from this edition and also carry `outside_snapshot_period`: the list was not
verified for that day, so check the source for later amendments. There is no
implicit clock or automatic refresh. Archive and explicitly load older snapshots when needed:
`Catalog::from_json`, Python `Catalog(snapshot_json)`, CLI `--snapshot file`.
The v1 `Catalog` accepts only the JP 化管法 schema; the separate `Registry`
below uses a version 2 schema for additional regimes.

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

The v1 catalog supplies the provenance foundation and Japanese 化管法 screen
(phases 1–2). The version 2 registry adds the Japanese law sources below
(phase 3). GHS, structured SDS I/O, mixture/scope rules and international
source adapters follow in the [acceptance ledger](../../docs/reference/regulatory-followups.md).
An SDS authoring/management application remains a separate project.

## Additional Japanese regimes (version 2)

`registry::Registry::japan()` / Python `regulatory.Registry()` indexes
official source editions for 安衛法 (`jp_ishl`), 毒劇法 (`jp_pdscl`) and
化審法 (`jp_cscl`). The v1 API and its source snapshot are unchanged.

```python
from chematic import regulatory

r = regulatory.screen(law="jp_ishl", cas="108-10-1", as_of="2027-04-01")
assert r.matches[0]["entry"]["codes"]["label_threshold_percent_raw"] == "0.1"
assert r.editions[0]["basis"] == "enacted_projection"

r = regulatory.screen(law="jp_pdscl", name="シアン化ナトリウム", as_of="2026-12-27")
assert any(m["entry"]["designation"] == "poison" for m in r.matches)
```

```sh
chematic regulatory --law jp_cscl --name トリクロロエチレン --as-of 2026-12-27
chematic regulatory --law jp_ishl --input master.jsonl --as-of 2027-04-01
```

Python `screen_many` retains per-record errors. A caller-held JSON **array**
of version 2 snapshots can be loaded with `Registry::from_json`, Python
`Registry(snapshots_json)` or CLI `--registry file --law ...`. The law selects
its jurisdiction; a conflicting explicit CLI jurisdiction is rejected.

- MHLW's 2026-06-05 workbook supplies current and enacted 2027/2028 ISHL
  label/SDS notification lists, representative CAS values, group child rows,
  condition notes and separate label/SDS threshold strings. Thresholds are
  source facts, not an automatic product determination. Changing one member
  of a shared statutory group preserves unchanged siblings.
- The poison act's schedules 1–3 and designation order's articles 1–3 retain
  subitem exclusions, paragraph context and the act's definition context.
  Statutory list membership is not a complete product-applicability decision.
- CSCL covers the enforcement order's class I/II specified-substance lists;
  it does **not** claim to be the existing-chemical inventory or all CSCL
  assessment/designation lists. Two real official editions, effective
  2026-06-17 and 2026-11-22, demonstrate amendment selection at the boundary.
- e-Gov statutory lists contain no CAS mapping. Names and exact statutory
  designation wording are searchable; guessed CAS aliases are never added.
  For example CAS-only CSCL queries can return insufficient information even
  when the corresponding statutory name is listed.

Each source record has an inclusive start and exclusive end. `inactive_matches`
retains matched future/expired editions. Overlapping sources and conflicts are
reported, not silently resolved by insertion order. The source edition's
effective start is not misrepresented as the original substance designation
date. A snapshot ID binds the original file hash **and** transformed content,
scope and coverage, so a changed transformation receives a different ID.

e-Gov sources are verified up to the retrieval date. A later date is still
answered from the newest archived edition, with `outside_snapshot_period` among
the reasons; a replaced edition is never used. The ISHL workbook
explicitly announces 2027/2028 changes: its separately labelled
`enacted_projection` covers the known timeline through 2028-04-01, not unknown
later amendments or a guarantee of future currency. Querying outside that
projection returns insufficient information. All list hits continue
to need review; four product-applicability statuses are not inferred from a
list hit or absence.

Source archives and normalized snapshots are retained in `data/registry/`.
`scripts/generators/import_regulatory_ishl.py` (openpyxl) and
`scripts/generators/import_regulatory_egov.py` (standard library) work on local
files only. The e-Gov importer accepts `--superseded-on` from the next official
edition. `scripts/checks/check_regulatory_sources.py` independently verifies
every archived source row/item and condition with ZIP/XML/JSON readers; CI
includes negative controls for lost conditions, thresholds and child rows.
MHLW and e-Gov permit attributed public-data reuse under their published terms:
https://www.mhlw.go.jp/chosakuken/index.html and https://laws.e-gov.go.jp/terms .
These data are edited by chematic, not endorsed by either publisher.

## Mixtures and reviewed applicability rules

`mixture::RuleSet` evaluates dated **supplied rules** over sourced composition,
identity relationships, group memberships, conversion factors and product facts.
`Applicable` / `NotApplicable` conclusions apply only to the specified rule and
reviewed inputs. They are not general legal clearance. List-screening APIs
retain their previous conservative behavior.

```rust
use chematic_regulatory::mixture::{Mixture, RuleSet};
let rules = RuleSet::japan_prtr()?;
let input = Mixture::from_json(&std::fs::read_to_string("reviewed-mixture.json")?)?;
let report = rules.evaluate(&input, &"2026-12-27".parse()?)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

The bundled **649 JP PRTR/SDS product rules** are imported from archived e-Gov
Act Article 14 and enforcement-order Articles 4–6/appendices I–II, verified on
2026-12-27. There are 23 special class-I 0.1 mass-percent thresholds and 25
explicit equivalent-mass bases (including cyanide, not just metals); other
thresholds are 1 mass percent, inclusive. The rules cover SDS product screening,
not annual PRTR business/tonnage reporting or every duty under these laws.

All targets are explicit legal-group IDs `jp-prtr:appendix-1:<ordinance-number>`
or `jp-prtr:appendix-2:<ordinance-number>`; these are **ordinance numbers, not
NITE management numbers**. No CAS-to-group membership is inferred. A membership
assertion must already account for the full legal wording, forms, solubility
and exclusions in that designation. Components outside a group require explicit
negative membership evidence; lack of evidence stays unknown.

Required fact: `sds_business_transfer`, covering the reviewed applicability of
the business-to-business SDS transfer context. Exempting facts (any yes excludes
that rule): `solid_nonpowder_through_handling`, `designated_substance_sealed`,
`general_consumer_product`, `recycled_resource`. These labels represent the
full legal conditions preserved in rule notes, not simplistic product guesses.
Each yes/no/unknown assertion requires a source and locator. Facts and composition
are asserted for `Mixture.as_of` only; another query date stays insufficient.

For a date after the rules were last verified, the concentrations are still
calculated and `outside_verified_rule_period` is reported, but no conclusion is
stated: `applicable` becomes `needs_review`, and `not_applicable` becomes
`insufficient_information`.

A weekly workflow compares the bundled sources with what the publishers publish
(`scripts/checks/check_regulatory_currency.py`). It fails when a source has
changed, or 7 days before the last verification is 90 days old.

Concentrations are exact decimal **strings** in percent, with up to nine
fractional digits. `"0.1"` means 0.1 percent, never fraction 0.1 or 0.1 ppm.
Mass, volume and mole bases are explicit and never silently converted. Element
or other equivalent-mass factors are supplied as exact numerator/denominator
ratios <=1, with sources; division rounds bounds outward. They are never
computed from guessed structures. All contributions and rule/input provenance
survive in the report.

- An interval wholly below the threshold or a reviewed excluding condition
  produces `not_applicable` for that rule only.
- A definitely sufficient concentration with reviewed scope/conditions produces
  `applicable` when every required input is resolved.
- Threshold-straddling intervals, conflicting evidence or unmodelled legal
  conditions produce `needs_review`.
- Missing identities, group memberships, relationships, factors, concentration,
  compatible basis, exclusions, composition or source editions produce
  `insufficient_information`. They never become a definitive negative by default.

Custom rule sets can target exact CAS identities or reviewed groups. Salt,
hydrate and isomer relationships require explicit sourced facts and an expressly
included form. Neither equal parent names nor structural similarity establishes
legal scope. Closed concentration intervals, incomplete mixtures, duplicate
component IDs, invalid percentages, broken evidence and conflicting Boolean
facts are all checked. Incomplete composition cannot establish a negative by
ignoring unlisted material.

```python
from chematic import regulatory
report = regulatory.evaluate_mixture(mixture_dict, as_of="2026-12-27")
report = regulatory.evaluate_mixture(mixture_dict, as_of="2026-12-27", rules=reviewed_rules_dict)
```

```sh
chematic mixture reviewed-mixture.json --as-of 2026-12-27
chematic mixture reviewed-mixture.json --rules reviewed-rules.json --as-of 2026-12-27
```

Opt-in WASM `regulatory` exposes `mixture_evaluate_json(mixture_json, as_of,
rules_json?)`. `chematic-sds::Document::mixture_input()` exports composition for
subsequent review with unknown forms and empty group/relationship/factor/fact
collections. It does not invent these inputs and rejects precision beyond the
mixture representation. Portable fixtures are explicitly synthetic QA only;
no synthetic production legal catalog is provided.

Rebuild and independently verify all 649 real-source rules offline:

```sh
python3 scripts/generators/import_prtr_mixture_rules.py \
  crates/chematic-regulatory/data/mixture/prtr-order.json \
  --act crates/chematic-regulatory/data/mixture/prtr-act.json \
  --retrieved-on 2026-12-27 --output local-rules.json
python3 scripts/checks/check_prtr_mixture_data.py
```

Source reuse follows [e-Gov PDL1 terms](https://laws.e-gov.go.jp/terms), separately
from the code license. Source hashes and edition/effective dates are retained.
Changing special designations, conversion lists, list sizes or threshold text
forces importer review instead of silently guessing new legal semantics.

## International source editions

Explicit local source adapters and exact source-identifier indexing cover EU
REACH/CLP, US TSCA, CN IECSC and KR K-REACH. See the [source/terms/import guide](../../docs/reference/international-regulatory-sources.md)
for supported official formats, real validation evidence, edition bounds and
incomplete-inventory semantics. No foreign database is redistributed; all
runtime lookups remain offline. Source absence never provides legal clearance.
