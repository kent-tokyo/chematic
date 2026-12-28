# chemilva-hs

Offline tariff tables for chemicals: HS chapters 28, 29 and 38, with Japan's
nine-digit statistical codes for imports and exports. It looks up codes and
searches descriptions in Japanese and English, and suggests candidates for a
single substance. It does **not** classify goods or
replace a ruling from customs.

```rust
use chemilva_hs::{Direction, State, Table};

let table = Table::japan(Direction::Import)?;
let day = "2026-12-28".parse()?;

let result = table.lookup(&"2914.11".parse()?, &day);
assert_eq!(result.state, State::Found);
assert_eq!(result.entry.unwrap().node.name, "アセトン");

let found = table.search("methanol", &day, 5)?;
assert_eq!(found.matches[0].entry.node.code.as_str(), "290511");

// A chapter outside the tables is reported, not forced into one of them.
assert_eq!(table.lookup(&"3004".parse()?, &day).state, State::OutOfScope);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Through the facade crate: enable `chemilva`'s `hs` feature and use
`chemilva::hs`. On the command line: `chemilva hs search methanol --as-of 2026-12-28`.

## Suggesting a code

`Estimator::suggest` takes what is known about one product and returns
candidates with their evidence. It is a starting point for review, never a
ruling, and it reports no probability.

```rust
use chemilva_hs::{Composition, Direction, Estimator, Product, Status, Table};

let estimator = Estimator::new(Table::japan(Direction::Import)?)?;
let mut product = Product {
    name: None,
    cas: Some("1310-73-2".into()),
    smiles: None,
    composition: None,
    intended_use: None,
    preparation_function: None,
    direction: Direction::Import,
    as_of: "2026-12-28".parse()?,
};
assert_eq!(estimator.suggest(&product)?.status, Status::NeedsInformation);

product.composition = Some(Composition::AqueousSolution);
assert_eq!(estimator.suggest(&product)?.candidates[0].code.as_str(), "281512");
# Ok::<(), Box<dyn std::error::Error>>(())
```

Candidates come from a list of about 90 substances that tariff lines name (CAS
numbers added by chematic), from exact matches of a name with a tariff line,
and, with the `structure` feature, from functional groups read out of a SMILES.
Structure alone gives a four-digit heading of chapter 29, not a subheading. A
group or element the rules do not recognise gives no heading. Uses that belong to
chapters 30 to 33 are `out_of_scope`. A preparation, or a solution whose solvent
suits it to a use, is not a chapter 28 or 29 product: its chapter 38 heading
follows from `preparation_function`, and without one the answer is
`needs_information`. Candidates list their Japanese nine-digit lines.

With the `sds` feature (`chemilva`'s `hs-sds`), `Product::from_sds` reads a
`chemilva-sds` document. It sets the composition only for a complete list with one
substance of at least 99 %, or one substance in water.

| Status | Meaning |
|---|---|
| `single_candidate` / `multiple_candidates` | Candidates that meet the conditions checked. |
| `needs_information` | For example the composition is unknown. No candidate is given. |
| `conflicting_evidence` | CAS, name and structure point to different lines. |
| `out_of_scope` | A chapter note or the product form sends it elsewhere. |
| `unknown` | Nothing here reads it. |

## Measured accuracy

`tests/evaluation.rs` runs the 19 chapter 29 and 38 cases that Japan Customs
published as classification examples (輸入貨物の品目分類事例), as listed on
2026-12-28. The inputs were typed by hand from each case's description, and the
SMILES for three of them were written from the stated name. The rules were
written before the cases were read.

| Measure | Result |
|---|---|
| Cases answered with a candidate | 9 of 19 |
| Chapter and heading correct, of those answered | 9 of 9 |
| Subheading (6 digits) | 0 of 19: these candidates are headings only |
| Held back (`unknown`) | 9 |
| Wrongly `out_of_scope` | 1 (a magnesium sulphate fertiliser that is 38.24) |

This is a small sample and does not show how the tool performs on other goods.

## What a lookup means

| State | Meaning |
|---|---|
| `found` | The code or description is in the table. |
| `not_found` | The chapter is held, but nothing matched. |
| `out_of_scope` | The chapter is not held. This says nothing about the goods. |
| `outside_source_period` | The basis date is before the table's version or on or after 2028-01-01, when HS 2028 enters into force. |

`basis.newer_than_verification` is true when the basis date is later than the day
the table was last compared with Japan Customs, which revises its tariff during
the year. A description often reads only together with its `groups` and its
parent codes, so both are returned.

## Data

| Table | Source version | Effective from |
|---|---|---|
| `jp-import` | 実行関税率表 (Japanese and English) | 2026-12-03 |
| `jp-export` | 輸出統計品目表 (Japanese) | 2026-01-01 |

Retrieved from Japan Customs on 2026-12-28 and reused under the Public Data
License 1.0 (<https://www.customs.go.jp/kyotsu/rules.htm>). The descriptions were
extracted and reformatted; duty rates, units and other columns are omitted.
出典：税関ホームページ（<https://www.customs.go.jp/>）を加工して作成。 Each file
records the URL and SHA-256 of every page it came from. Rebuild them with
`scripts/build_data.py`.

The WCO's nomenclature text and Explanatory Notes are not included.
