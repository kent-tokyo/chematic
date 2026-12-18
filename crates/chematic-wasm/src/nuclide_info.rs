use chematic_core::Element;
use chematic_nuclear_data::{LifetimeKind, nuclides};
use wasm_bindgen::prelude::*;

/// JSON union of RDKit isotope masses and NUBASE2020 ground-state lifetimes.
/// Missing fields are null. Lifetime values preserve source qualifiers and units.
#[wasm_bindgen]
pub fn nuclide_info_json(atomic_number: f64) -> Result<String, JsValue> {
    if !atomic_number.is_finite()
        || atomic_number.fract() != 0.0
        || !(1.0..=118.0).contains(&atomic_number)
    {
        return Err(JsValue::from_str(
            "atomic_number must be an integer between 1 and 118",
        ));
    }
    let element = Element::from_atomic_number(atomic_number as u8)
        .ok_or_else(|| JsValue::from_str("invalid atomic number"))?;
    let rows: Vec<_> = nuclides(element).into_iter().map(|record| {
        let lifetime = record.lifetime.map(|life| serde_json::json!({
            "kind": match life.kind {
                LifetimeKind::Stable => "stable", LifetimeKind::ParticleUnstable => "particle_unstable",
                LifetimeKind::Reported => "reported", LifetimeKind::Unknown => "unknown",
            },
            "value": life.value, "unit": life.unit, "uncertainty": life.uncertainty,
        }));
        serde_json::json!({"mass_number": record.mass_number, "mass_da": record.mass_da,
            "natural_abundance": record.natural_abundance, "lifetime": lifetime})
    }).collect();
    serde_json::to_string(&rows).map_err(|e| JsValue::from_str(&e.to_string()))
}
