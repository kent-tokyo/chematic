//! Nuclide mass and abundance lookup for JavaScript.
use chematic_core::{Element, atomic_weight};
use wasm_bindgen::prelude::*;

/// Return a JSON array of `[mass_number, mass_da, natural_abundance]` tuples.
/// Abundance is a fraction or null if no positive value is reported. Null does
/// not imply instability. Half-lives and stability are not included.
#[wasm_bindgen]
pub fn isotope_catalog_json(atomic_number: f64) -> Result<String, JsValue> {
    if !atomic_number.is_finite()
        || atomic_number.fract() != 0.0
        || !(1.0..=118.0).contains(&atomic_number)
    {
        return Err(JsValue::from_str(
            "atomic_number must be an integer between 1 and 118",
        ));
    }
    let element = Element::from_atomic_number(atomic_number as u8)
        .ok_or_else(|| JsValue::from_str("atomic_number must be between 1 and 118"))?;
    let values: Vec<_> = atomic_weight::isotopes(element)
        .map(|i| (i.mass_number, i.mass_da, i.natural_abundance))
        .collect();
    serde_json::to_string(&values).map_err(|e| JsValue::from_str(&e.to_string()))
}
