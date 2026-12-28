# chemilva-hs

Offline tariff tables for chemicals: HS chapters 28, 29 and 38, with Japan's
nine-digit statistical codes for imports and exports. It looks up codes and
searches descriptions in Japanese and English. It does **not** classify goods or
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

## What a result means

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
