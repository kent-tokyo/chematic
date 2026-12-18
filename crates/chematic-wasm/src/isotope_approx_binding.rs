use chematic_chem::{ApproximateIsotopeDistribution, ApproximateIsotopeOptions};
use wasm_bindgen::prelude::*;

pub(crate) fn options(
    bin_width_da: f64,
    max_discarded_probability: f64,
    max_peaks: usize,
    max_intermediate_peaks: usize,
    max_interactions: usize,
) -> Result<ApproximateIsotopeOptions, JsValue> {
    if max_peaks > 10_000 || max_intermediate_peaks > 100_000 || max_interactions > 5_000_000 {
        return Err(JsValue::from_str(
            "isotope approximation: browser limit exceeded",
        ));
    }
    Ok(ApproximateIsotopeOptions {
        bin_width_da,
        max_discarded_probability,
        max_peaks,
        max_intermediate_peaks,
        max_interactions,
    })
}

pub(crate) fn serialize(result: ApproximateIsotopeDistribution) -> Result<String, JsValue> {
    let peaks: Vec<_> = result.peaks.iter().map(|p| serde_json::json!({
        "mass_da":p.mass_da, "relative_intensity":p.relative_intensity, "probability":p.probability,
    })).collect();
    let out = serde_json::json!({"peaks":peaks,
        "discarded_probability":result.discarded_probability,
        "retained_probability":result.retained_probability,
        "mass_error_bound_da":result.mass_error_bound_da,
        "interactions":result.interactions})
    .to_string();
    if out.len() > crate::WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str(
            "isotope approximation: output limit exceeded",
        ));
    }
    Ok(out)
}
