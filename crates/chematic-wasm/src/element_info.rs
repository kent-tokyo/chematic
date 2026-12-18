//! PubChem periodic table properties for JavaScript.
use wasm_bindgen::prelude::*;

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
