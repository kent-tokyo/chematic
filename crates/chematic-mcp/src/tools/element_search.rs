//! Bounded periodic-table and numeric property search.
use super::ToolCallError;
use chematic_elements::search::{
    Block, ElementFilter, NumericProperty, PropertyRange, search_with_ranges,
};
use serde::Deserialize;
use serde_json::{Value, json};
use std::collections::BTreeMap;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    period: Option<u8>,
    group: Option<u8>,
    block: Option<String>,
    category: Option<String>,
    min_electronegativity: Option<f64>,
    ranges: Option<BTreeMap<String, Bounds>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Bounds {
    min: Option<f64>,
    max: Option<f64>,
}

pub(super) fn run(args: &Value) -> Result<Value, ToolCallError> {
    let input: Input = serde_json::from_value(args.clone())
        .map_err(|e| ToolCallError::invalid_args(format!("invalid element search: {e}")))?;
    if input
        .category
        .as_ref()
        .is_some_and(|s| s.chars().count() > 64)
    {
        return Err(ToolCallError::invalid_args(
            "category exceeds 64 characters",
        ));
    }
    let block = input
        .block
        .as_deref()
        .map(|s| match s.to_ascii_lowercase().as_str() {
            "s" => Ok(Block::S),
            "p" => Ok(Block::P),
            "d" => Ok(Block::D),
            "f" => Ok(Block::F),
            _ => Err(ToolCallError::invalid_args("block must be s, p, d or f")),
        })
        .transpose()?;
    let ranges: Vec<_> = input
        .ranges
        .unwrap_or_default()
        .into_iter()
        .map(|(name, range)| {
            let property = NumericProperty::parse(&name).ok_or_else(|| {
                ToolCallError::invalid_args(format!("unknown numeric property: {name}"))
            })?;
            Ok(PropertyRange {
                property,
                min: range.min,
                max: range.max,
            })
        })
        .collect::<Result<_, ToolCallError>>()?;
    let filter = ElementFilter {
        period: input.period,
        group: input.group,
        block,
        category: input.category.as_deref(),
        min_electronegativity: input.min_electronegativity,
    };
    let results: Vec<_> = search_with_ranges(&filter, &ranges)
        .into_iter()
        .map(|e| json!({"atomic_number":e.atomic_number(), "symbol":e.symbol()}))
        .collect();
    Ok(json!({"results":results}))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filters_blocks_and_ranges_and_rejects_invalid_input() {
        for block in ["s", "P", "d", "f"] {
            assert!(
                !run(&json!({"block": block})).unwrap()["results"]
                    .as_array()
                    .unwrap()
                    .is_empty()
            );
        }
        let filtered =
            run(&json!({"period": 2, "block": "p", "ranges": {"electronegativity": {"min": 3.0}}}))
                .unwrap();
        let symbols: Vec<_> = filtered["results"]
            .as_array()
            .unwrap()
            .iter()
            .map(|e| e["symbol"].as_str().unwrap())
            .collect();
        assert!(symbols.contains(&"O"));
        assert!(symbols.contains(&"F"));
        assert!(!symbols.contains(&"C"));
        for invalid in [
            json!({"category": "x".repeat(65)}),
            json!({"block": "g"}),
            json!({"ranges": {"not_a_property": {"min": 1.0}}}),
            json!({"ranges": {"electronegativity": {"min": "bad"}}}),
            json!({"unexpected": true}),
        ] {
            assert!(run(&invalid).is_err(), "{invalid}");
        }
    }
}
