# chematic-ghs

Offline lookup and conservative normalization of **published GHS facts**.
This crate does not predict toxicity, classify products automatically, infer
H/P codes from molecular structure, or guarantee regulatory compliance.

## Data and meaning

Local integration verification of the NITE integrated workbook covered **3,476 source records × 35
endpoints**. Individual benzene/formaldehyde source pages additionally supply
published H/P wording, pictogram codes, signal words, classification years and
guidance. These are separate evidence editions, not a merged consensus.
There are 121,730 endpoint evidence rows including those two pages.

Bulk source cells have no H/P or label columns: `label_elements_reported` is
`false` and those fields remain empty. Empty fields therefore do not imply
that no label is needed. Use the explicit acquisition/import tools below to
add individual pages for any other published NITE record, or load local data
under the caller's rights. The acquisition path was also exercised on real
ethanol and sulfuric-acid pages, with separately acquired local data.

| State | Meaning |
|---|---|
| `classified` | Recognized published category syntax; qualifiers remain in `raw`. |
| `not_classified` | Source says the category does not apply; not a general safety claim. |
| `out_of_scope` | The endpoint is outside classification scope. |
| `insufficient_data` | Source says classification cannot be made. |
| `not_provided` | Source supplies no classification for this cell. |
| `unrecognized` | Preserve unfamiliar or mixed wording without forcing a category. |

Full-width category digits are normalized; original wording is retained.
`categories` lists literal tokens only, not unrestricted classifications.
For example, target-organ restrictions must still be read from `raw`.
Three mixed/qualified bulk cells remain explicitly `unrecognized`; they are
not dropped or converted into "not hazardous". Unknown future syntax also
stays visible. Conflicting endpoint wording across source evidence is listed
in `conflicting_endpoints`; the library does not choose a winner.

One benzene STOT endpoint publishes both **危険** and **警告** for different
qualified categories. `signal_words` retains both, with the category/target
organ text. H/P codes, pictograms and signal words are copied only from
published source rows. No category-to-label inference occurs.

## Rust

```rust
use chematic_ghs::{Catalog, Identifier, LookupState};
let catalog = Catalog::from_json(&std::fs::read_to_string("local-catalog.json")?)?;
let result = catalog.lookup(
    &Identifier::Cas("71-43-2".into()), "JP", &"2026-12-27".parse()?
)?;
assert_eq!(result.state, LookupState::Found);
// Inspect every evidence record and its source before using its label data.
```

`Catalog::from_json` accepts a local JSON array of `Dataset` objects. Source
hashes, URLs, terms, processing disclosure and source locators are mandatory.
Inputs are trusted caller-held data, not authenticated publisher signatures.
No HTTP feature or network stack is enabled. The optional facade capability
is `chematic = { version = "1.3", features = ["ghs"] }`.

## Python and CLI

```python
from chematic import ghs
catalog = ghs.Catalog(open("local-catalog.json").read())
result = catalog.lookup(cas="71-43-2", jurisdiction="JP", as_of="2026-12-27")
for evidence in result.matches:
    source = result.sources[evidence["dataset_id"]]
    print(source["url"], evidence["record"]["classifications"])

results = catalog.lookup_many([{"cas": "71-43-2"}, {"cas": "bad"}], as_of="2026-12-27")
assert isinstance(results[1], ghs.LookupError)
```

```sh
chematic ghs --catalog local-catalog.json --cas 71-43-2 --as-of 2026-12-27
chematic ghs --catalog local-catalog.json --input master.jsonl --as-of 2026-12-27
chematic ghs --catalog local-catalog.json --name エタノール --as-of 2026-12-27
```

The JSONL protocol preserves physical line numbers and per-record errors,
with a 1 MiB line limit. Python `Catalog(datasets_json)` reuses a local index.
CAS/name queries never send confidential identities to an external service.
Groups and source records without confirmed CAS remain searchable by their
published names. The library never substitutes one representative CAS.

## WASM / Node

`chematic-wasm` features `ghs` and `regulatory` are explicit opt-ins.
`new GhsCatalog(datasets_json)` builds a reusable local index; `.lookup(query_json,
jurisdiction, as_of)` returns the same JSON schema as Rust/Python/CLI.
The one-shot `ghs_lookup_json` requires the local datasets argument. Missing
data produce an error, and no network request. Optional regulatory exports
are `regulatory_lookup_json` and `regulatory_screen_json`. These bindings
were checked on an actual wasm-bindgen Node artifact, not a published npm
package or physical device.

## Source acquisition, terms and updates

Source: NITE integrated GHS classification results, retrieved **2026-12-27**:
https://www.chem-info.nite.go.jp/chem/ghs/ghs_nite_download.html .
The source describes the latest integrated results and JIS 2019 presentation,
with explicit reasons for non-classification. It permits reference/copying
for GHS labels/SDS; responsibility for documents remains with their author.
Publisher terms apply separately from this crate's MIT/Apache code license.
These data were **processed by chematic, not created or endorsed by NITE**.

**No NITE GHS workbook, HTML page or transformed database is redistributed**
by this repository/package. The individual GHS terms allow reference/copying
for labels/SDS, but do not establish general database redistribution rights;
NITE's [general policy](https://www.nite.go.jp/homepage/policy.html) also applies.
Callers must review their intended use and any required permission. Code
licensing does not grant rights in acquired data. `Catalog::default()` is empty.

Imported datasets carry original SHA-256, attribution and processing notes.
`available_from` and exclusive `available_until` bound the verified edition,
by default to the retrieval day only. Retrieval does not establish historical
classification dates or future legal applicability.

Acquisition is a separate, explicit action. It sends only chosen public
classification IDs, not compound names, structures or a chemical master:

```sh
python3 scripts/generators/acquire_ghs_nite.py --download \
  --output new-source-directory --record-id m-nite-64-17-5
python3 scripts/generators/import_ghs_nite.py \
  new-source-directory/ghs-nite-all.xlsx \
  --html new-source-directory/m-nite-64-17-5.html \
  --retrieved-on YYYY-MM-DD --output local-catalog.json
```

Review source terms and the acquisition manifest first. The fetcher uses
verified HTTPS, size/time limits, one-second request spacing and a fresh
directory; source IDs are validated. The importer works locally (`openpyxl`
is needed for XLSX). Both unknown classifications and multiple published
signal words survive. Never invent missing code text or chemical identities.

`scripts/checks/check_ghs_nite_data.py` independently checks every raw bulk
cell with ZIP/XML readers and every locally acquired HTML label row with a separate
row-scoped parser. Negative controls reject generated bulk labels, dropped
H codes and lost qualified signal words. Source retrieval and local-data
loading do not establish that a classification is mandatory in all regions.

## Verification

Portable Rust/Python/CLI/Node tests use clearly labelled original synthetic
QA data, excluded from the published crate. Real-source integration tests
are opt-in. Local validation on 2026-12-27 checked all 121,730 endpoint rows,
including two full published HTML records and negative controls for lost codes
and qualified signal words. Reproduce after acquisition with:

```sh
export SCHEMATIC_GHS_NITE_DIR=/path/to/local-validation-sources
python3 scripts/checks/check_ghs_nite_data.py
python3 -m unittest scripts.tests.test_ghs_nite_import
cargo test -p chematic-ghs --test nite_integration -- --ignored
```

The directory contains `ghs-nite-all.xlsx`, `ghs-benzene.html`,
`ghs-formaldehyde.html`, and their imported `nite-integrated.json`. These
real-source files stay with the caller and are not CI fixtures.

## Comparing published wording

`endpoint_key` gives one key for an endpoint named in Japanese, English, Chinese
or Korean, and `compare` judges two category strings as equivalent, different,
differing only in qualifiers, or undetermined. Wording that is not fully
understood is never called equivalent unless it is identical.
