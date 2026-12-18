use chematic_core::Element;
use chematic_nuclear_data::{evaluated_mass, natural_evaluated_mass};
use wasm_bindgen::prelude::*;

use crate::MolHandle;

#[wasm_bindgen]
impl MolHandle {
    /// Bounded approximate isotope peaks using NUBASE2020 masses.
    pub fn isotope_distribution_approximate_nubase2020_json(
        &self,
        bin_width_da: f64,
        max_discarded_probability: f64,
        max_peaks: usize,
        max_intermediate_peaks: usize,
        max_interactions: usize,
    ) -> Result<String, JsValue> {
        let options = crate::isotope_approx_binding::options(
            bin_width_da,
            max_discarded_probability,
            max_peaks,
            max_intermediate_peaks,
            max_interactions,
        )?;
        let result = chematic_chem::isotope_distribution_approximate_with_mass_lookups(
            &self.inner,
            options,
            |element, a| natural_evaluated_mass(element, a).map(|mass| mass.atomic_mass_u()),
            |element, a| evaluated_mass(element, a).map(|mass| mass.atomic_mass_u()),
        )
        .map_err(|e| JsValue::from_str(&format!("isotope approximation: {e}")))?;
        crate::isotope_approx_binding::serialize(result)
    }

    /// Neutral isotope peaks using NUBASE2020 masses and RDKit abundances.
    /// Each JSON object has `mass` (u) and normalized `abundance` fields.
    pub fn isotope_distribution_nubase2020_json(&self, resolution: f64) -> Result<String, JsValue> {
        let dist = chematic_chem::isotope_distribution_checked_with_mass_lookups(
            &self.inner,
            resolution,
            1_000_000,
            |element, mass_number| {
                natural_evaluated_mass(element, mass_number).map(|mass| mass.atomic_mass_u())
            },
            |element, mass_number| {
                evaluated_mass(element, mass_number).map(|mass| mass.atomic_mass_u())
            },
        )
        .map_err(|e| JsValue::from_str(&format!("isotope distribution: {e:?}")))?;
        let rows: Vec<_> = dist
            .into_iter()
            .map(|(mass, abundance)| serde_json::json!({"mass": mass, "abundance": abundance}))
            .collect();
        serde_json::to_string(&rows).map_err(|e| JsValue::from_str(&e.to_string()))
    }
}

/// Return a NUBASE2020 ground-state mass as JSON, or JSON null when absent.
#[wasm_bindgen]
pub fn evaluated_nuclide_mass_json(
    atomic_number: f64,
    mass_number: f64,
) -> Result<String, JsValue> {
    if !atomic_number.is_finite()
        || atomic_number.fract() != 0.0
        || !(1.0..=118.0).contains(&atomic_number)
    {
        return Err(JsValue::from_str(
            "atomic_number must be an integer between 1 and 118",
        ));
    }
    if !mass_number.is_finite()
        || mass_number.fract() != 0.0
        || !(1.0..=65535.0).contains(&mass_number)
    {
        return Err(JsValue::from_str(
            "mass_number must be an integer between 1 and 65535",
        ));
    }
    let element = Element::from_atomic_number(atomic_number as u8)
        .ok_or_else(|| JsValue::from_str("invalid atomic number"))?;
    let result = evaluated_mass(element, mass_number as u16).map(|mass| {
        serde_json::json!({
            "mass_number": mass.mass_number,
            "mass_excess_kev": mass.mass_excess_kev,
            "uncertainty_kev": mass.uncertainty_kev,
            "mass_estimated": mass.mass_estimated,
            "uncertainty_estimated": mass.uncertainty_estimated,
            "atomic_mass_u": mass.atomic_mass_u(),
            "uncertainty_u": mass.uncertainty_u(),
        })
    });
    serde_json::to_string(&result).map_err(|e| JsValue::from_str(&e.to_string()))
}
