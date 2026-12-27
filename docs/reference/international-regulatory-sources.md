# International regulatory source adapters

These adapters extend `chematic-regulatory::registry` to **caller-held, dated
source editions** for EU REACH/CLP, US TSCA, Chinese IECSC and Korean K-REACH.
They do not establish full legal coverage or determine product compliance.
No foreign source workbook, PDF, ZIP or converted database is redistributed in
this repository or the published Rust/Python/WASM packages.

## Where the information comes from

| Profile | Official source artifact | Preserved facts and scope |
|---|---|---|
| `us-tsca-zip` | [EPA public inventory ZIP](https://www.epa.gov/tsca-inventory/how-access-tsca-inventory), July 2026 tables | Both `TSCAINV` and `PMNACC`; public CAS/name, generic confidential identities/accessions, activity, flags, definitions, UVCB and expiration fields. Public/generic inventory presence is not permission to manufacture/import. |
| `kr-kreach-annex1-xlsx`, `kr-kreach-annex2-xlsx` | [Official Notice 2026-103](https://www.law.go.kr/admRulLsInfoP.do?admRulSeq=2100000278190), 2026-04-28, attached Excel files | Both existing-chemical annexes, KE/notice IDs, all source names/CAS wording, deletion markers and global hydrate/anhydrous footnotes. Other recognition provisions/annexes and registration obligations need separate review. |
| `cn-iecsc-2013-pdf` | [MEE official 2013 baseline](https://www.mee.gov.cn/gkml/hbb/bgg/201301/t20130131_245810.htm), PDF inside official RAR | Public names/aliases/formulas/CAS-or-serial field and the generic/serial table. This is the 2013 baseline; later amendments are not silently merged. |
| `cn-iecsc-2026-additions-pdf`, `cn-iecsc-2026-registered-pdf` | [MEE Notice 2026-40](https://www.mee.gov.cn/xxgk2018/xxgk/xxgk01/202608/t20260806_1163640.html), 2026-08-04, both attached PDFs | All 4 existing additions and 482 registered additions, including generic serial identities and new-use management conditions. These supplements do not make the 2013 baseline a complete current inventory. |
| `eu-clp-annex6-pdf` | [EC official Annex VI PDF](https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32008R1272_chemkt_clp_annex_6.pdf), source header 2026-05-01 | Table 3 index/EC/CAS identifiers, harmonised categories/H codes, label elements, supplementary statements, specific limits, M-factors, ATEs and notes. Retain every qualifier; no product classification or missing-label inference. |
| `eu-reach-annex14-pdf` | [EC official Annex XIV PDF](https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32006R1907_chemkt_reach_annex_14.pdf), source header 2023-12-01 | Authorisation main entries, intrinsic properties, latest application/sunset dates, exempt uses and review periods. These transition dates are distinct from source-edition dates. |
| `eu-reach-annex17-pdf` | [EC official Annex XVII PDF](https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32006R1907_chemkt_reach_annex_17.pdf), source header 2026-05-11 | Main restriction entries, lettered entries and shared restrictions/exemptions across merged cells/pages (e.g. 28–30). Appendix-based scopes are retained as references, not expanded into guessed CAS memberships. |

EU consolidations are documentation tools; authenticated Official Journal acts
and later amendments take precedence. These are the editions actually acquired
and tested, **not a claim that the convenience URLs contain the latest law**.
An older annex is not relabelled as today's full REACH/CLP database.

Raw extracted rows, source-specific flags, original identifier wording, source
locators, hashes, retrieval dates, terms, processing disclosures and source
edition dates survive in every local snapshot. Three Korean source CAS fields
fail checksum validation: their raw text and explicit identity warnings remain,
with no repaired/invented CAS index. Deletion and inactive flags remain visible;
they are never silently discarded or treated as unrestricted use.

## Acquisition and local import

Acquisition is separate and explicit. It sends only a chosen public-source URL,
never a compound query, structure, formulation or confidential chemical master.
Review the intended use and source rights before setting the acknowledgement:

```sh
python3 scripts/generators/acquire_international_regulatory.py us-tsca-zip \
  --download --rights-reviewed --output new-source-directory
python3 scripts/generators/import_international_regulatory.py us-tsca-zip \
  new-source-directory/epa-tsca.zip --retrieved-on YYYY-MM-DD \
  --download-url https://www.epa.gov/system/files/other-files/2026-05/csv-non-cbi-tsca-inventory.zip \
  --rights-reviewed --output local-tsca.json
```

`--rights-reviewed` records the caller's responsibility; it does not grant a
license or waive publisher conditions. Downloads use verified HTTPS, format
signature/size/time limits and a fresh directory. The manifest records URL,
retrieval time, size, SHA-256 and completion/failure state. No updates occur at
runtime. Preserve older manifests and source files when checking a new edition.

The importer operates locally. EPA ZIP/CSV parsing uses the Python standard
library; Korean XLSX parsing needs `openpyxl`; PDF extraction needs `PyMuPDF`.
These are optional source-maintenance tools, not Rust/runtime dependencies.
The IECSC baseline download is an RAR: extract only its named PDF locally,
without unpacking arbitrary archive paths, then import that PDF:

```sh
bsdtar -xOf china-2013.rar '名录2013年版.pdf' > china-2013.pdf
python3 scripts/generators/import_international_regulatory.py cn-iecsc-2013-pdf \
  china-2013.pdf --retrieved-on YYYY-MM-DD --rights-reviewed \
  --download-url https://www.mee.gov.cn/gkml/hbb/bgg/201301/W020130131548538924943.rar \
  --output local-iecsc-2013.json
```

PDF layouts can change. Missing/duplicate source rows or ambiguous unruled rows
fail for review; the importer does not silently drop them. For the known 2013
baseline, numeric source ordinals account for all public and generic records.
Word geometry recovers unruled/merged rows using the actual source column and
ordinal-cell boundaries, so one record cannot absorb its neighbor’s CAS/name.
An optional `SCHEMATIC_IECSC_TABLE_CACHE=/local/cache.json` retains local
extraction work; caches must match the source hash and extractor version.
They are caller-held derived data and still need the independent source checks.

Each output is a JSON **array** of v2 snapshots, ready to load. To use several
editions/regimes, concatenate their arrays locally; never overwrite old source
history or assume that later input replaces conflicting evidence. Coverage is
bounded to the retrieval/verification day by default. Per-entry dates retain
published legal-edition dates when known; otherwise they explicitly denote the
retrieved edition, not an invented original registration date. A covered date
means evidence is available from this source edition, not complete legal currency.

## Offline lookup

```python
from chematic import regulatory
with open("local-tsca.json") as f:
    registry = regulatory.Registry(f.read())
r = registry.screen(cas="71-43-2", law="us_tsca", as_of="2026-12-27")
# Use the accession number supplied in your own source record:
r = registry.screen_code("accession_number", accession, law="us_tsca", as_of="2026-12-27")
```

```sh
chematic regulatory --law us_tsca --registry local-tsca.json \
  --cas 71-43-2 --as-of 2026-12-27
chematic regulatory --law kr_kreach --registry local-kreach.json \
  --namespace ke_number --code KE-02150 --as-of 2026-12-27
```

Rust `Registry::lookup_code(namespace, value, law, date)` uses a reusable index.
Namespaces are explicit: `ec_number`, `index_number`, `ke_number`, `inventory_id`,
`accession_number`, `pmn_number`, `serial_number`, `entry_number`. Identifiers
are never inferred from their spelling. Multi-values in normalized identifier
fields use `|`; original publisher fields remain separate. All candidates and
conflicts survive, including identical source IDs in differing editions.

Opt-in WASM `regulatory` provides
`regulatory_code_lookup_json(namespace, value, law, as_of, snapshots_json)`.
CAS/name screening also uses the existing `regulatory_screen_json` export.
`new RegulatoryRegistry(snapshots_json)` reuses the local index through
`.screen` and `.screen_code` for large batches. Caller-local foreign data are required; there is no hidden foreign catalog or
network request. All list hits remain `needs_review`; absent identities/lists,
uncertain scopes and unsupported/stale dates remain `insufficient_information`.
The separate mixture engine needs reviewed applicability rules and facts.

## Terms and validation boundary

The importer records publisher reuse references and processing attribution:
[EPA disclaimers](https://www.epa.gov/web-policies-and-procedures/epa-disclaimers),
[EU legal notice](https://eur-lex.europa.eu/content/legal-notice/legal-notice.html),
[MEE website statement](https://www.mee.gov.cn/home/wzsm/) and
[Korean statutory public-work reuse guidance](https://www.mcst.go.kr/site/s_policy/copyright/question/question07.jsp).
The Korean link explains the statutory framework, not a blanket workbook license.
Caller-held rights, third-party identifiers and intended redistribution still need
review. Code licensing conveys no rights in acquired databases. ECHA convenience
databases and NITE general CHRIP CAS exports are not bundled as substitutes.

Portable Rust/Python/CLI/WASM tests use original synthetic QA data only. Real
integration tests require explicitly acquired local artifacts and imported arrays:

```sh
export SCHEMATIC_INTERNATIONAL_DIR=/path/to/local-sources
cargo test -p chematic-regulatory --test international -- --include-ignored
python3 scripts/checks/check_international_sources.py
```

Use the filenames in `check_international_sources.py` to reproduce local checks.
Independent CSV and ZIP/XML checks compare every EPA/Korean source field/row,
including global conditions/deletions. Separate Poppler PDF extraction checks
source identifiers and raw-column consistency, plus selected shared conditions.
It is not an independent legal interpretation or a proof of every PDF layout.
The receipt in `validation/results/international_regulatory_sources-current.json`
records exact local counts, artifacts and verification scope without publishing
the acquired databases. No evidence here establishes full national compliance.
