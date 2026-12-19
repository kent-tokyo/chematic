//! PubChem periodic table properties for JavaScript.
use wasm_bindgen::prelude::*;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ElementSearchInput {
    period: Option<u8>,
    group: Option<u8>,
    block: Option<String>,
    category: Option<String>,
    min_electronegativity: Option<f64>,
    ranges: Option<std::collections::BTreeMap<String, RangeInput>>,
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct RangeInput {
    min: Option<f64>,
    max: Option<f64>,
}

/// Search by a JSON object containing optional `period`, `group`, `block`,
/// `category` and `min_electronegativity`. Returns an array of atomic numbers
/// and symbols in atomic-number order. Missing electronegativity does not
/// match a minimum. Unknown fields and invalid block names are rejected.
#[wasm_bindgen]
pub fn search_elements_json(query: &str) -> Result<String, JsValue> {
    use chematic_elements::search::{
        Block, ElementFilter, NumericProperty, PropertyRange, search_with_ranges,
    };
    if query.len() > 4096 {
        return Err(JsValue::from_str("element search query exceeds 4096 bytes"));
    }
    let input: ElementSearchInput = serde_json::from_str(query)
        .map_err(|e| JsValue::from_str(&format!("invalid element search: {e}")))?;
    let block = match input.block.as_deref() {
        None => None,
        Some(value) => Some(match value.to_ascii_lowercase().as_str() {
            "s" => Block::S,
            "p" => Block::P,
            "d" => Block::D,
            "f" => Block::F,
            _ => return Err(JsValue::from_str("block must be s, p, d or f")),
        }),
    };
    let filter = ElementFilter {
        period: input.period,
        group: input.group,
        block,
        category: input.category.as_deref(),
        min_electronegativity: input.min_electronegativity,
    };
    let ranges: Vec<_> = input
        .ranges
        .unwrap_or_default()
        .into_iter()
        .map(|(name, range)| {
            let property = NumericProperty::parse(&name)
                .ok_or_else(|| JsValue::from_str(&format!("unknown numeric property: {name}")))?;
            Ok(PropertyRange {
                property,
                min: range.min,
                max: range.max,
            })
        })
        .collect::<Result<_, JsValue>>()?;
    let matches: Vec<_> = search_with_ranges(&filter, &ranges)
        .into_iter()
        .map(|e| serde_json::json!({"atomic_number": e.atomic_number(), "symbol": e.symbol()}))
        .collect();
    serde_json::to_string(&matches).map_err(|e| JsValue::from_str(&e.to_string()))
}

/// Look up an element by English name or symbol, ignoring ASCII case.
/// Returns a JSON object or `null` when the name is unknown. Numeric fields
/// are `null` when unavailable. Atomic radii are van der Waals radii in pm;
/// density is in g/cm³ at 0 °C and 1 atm. Group-style valence and
/// outer-shell electron counts use different conventions; the former is
/// not a prediction of the electrons in a particular chemical bond.
#[wasm_bindgen]
pub fn element_info_json(query: &str) -> String {
    let Some(element) = chematic_elements::find(query) else {
        return "null".to_owned();
    };
    let p = chematic_elements::properties(element);
    serde_json::json!({
        "atomic_number": element.atomic_number(),
        "symbol": element.symbol(),
        "name": p.name,
        "period": chematic_elements::period(element),
        "group": chematic_elements::group(element),
        "electron_configuration": p.electron_configuration,
        "electron_shells": chematic_elements::electron_shells(element),
        "outer_shell_electrons": chematic_elements::outer_shell_electrons(element),
        "group_style_valence_electrons": chematic_elements::group_style_valence_electrons(element),
        "oxidation_states": p.oxidation_states,
        "standard_state": p.standard_state,
        "category": p.category,
        "electronegativity": p.electronegativity,
        "atomic_radius_pm": p.atomic_radius_pm,
        "ionization_energy_ev": p.ionization_energy_ev,
        "electron_affinity_ev": p.electron_affinity_ev,
        "melting_point_k": p.melting_point_k,
        "boiling_point_k": p.boiling_point_k,
        "density_g_cm3": p.density_g_cm3,
    })
    .to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn lookup_preserves_identity_and_missing_values() {
        let fe: serde_json::Value = serde_json::from_str(&element_info_json("iron")).unwrap();
        assert_eq!(fe["symbol"], "Fe");
        assert_eq!(fe["atomic_number"], 26);
        assert_eq!(fe["group"], 8);
        let og: serde_json::Value = serde_json::from_str(&element_info_json("Og")).unwrap();
        assert!(og["electronegativity"].is_null());
        assert_eq!(element_info_json("unknown"), "null");
    }
}
