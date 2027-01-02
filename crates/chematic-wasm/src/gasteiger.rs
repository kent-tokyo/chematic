use crate::{MolHandle, WASM_MAX_ATOMS, bounded_json_string, enforce_wasm_input_len};
use chematic_chem::{GasteigerOptions, gasteiger_charges_with};
use wasm_bindgen::prelude::*;

#[derive(serde::Deserialize, Default)]
#[serde(default, deny_unknown_fields)]
struct Settings {
    iterations: Option<usize>,
    parameters: Vec<Option<(f64, f64, f64)>>,
    initial_charges: Option<Vec<f64>>,
    strict: bool,
}

/// Gasteiger charges with diagnostics and extrema.
///
/// `options_json` is `""` or an object with any of `iterations`, `parameters`
/// (`[a, b, c]` or `null` per atom), `initial_charges` and `strict`. A value
/// that is not finite is written as `null`.
#[wasm_bindgen]
pub fn gasteiger_report_json(mol: &MolHandle, options_json: &str) -> Result<String, JsValue> {
    enforce_wasm_input_len("Gasteiger options", options_json)?;
    if mol.inner.atom_count() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str("molecule too large"));
    }
    let settings: Settings = if options_json.is_empty() {
        Settings::default()
    } else {
        serde_json::from_str(options_json).map_err(|e| JsValue::from_str(&e.to_string()))?
    };
    let defaults = GasteigerOptions::default();
    let options = GasteigerOptions {
        iterations: settings.iterations.unwrap_or(defaults.iterations),
        parameters: settings.parameters,
        initial_charges: settings.initial_charges,
        strict: settings.strict,
    };
    let result = gasteiger_charges_with(&mol.inner, &options)
        .map_err(|e| JsValue::from_str(&e.to_string()))?;
    let atoms = |list: &[chematic_core::AtomIdx]| list.iter().map(|a| a.0).collect::<Vec<u32>>();
    let extrema = result.extrema();
    bounded_json_string(&serde_json::json!({
        "charges": result.charges,
        "hydrogen_charges": result.hydrogen_charges,
        "unparameterized_atoms": atoms(&result.unparameterized_atoms),
        "non_finite_atoms": atoms(&result.non_finite_atoms),
        "max": extrema.map(|e| e.max),
        "min": extrema.map(|e| e.min),
        "max_abs": extrema.map(|e| e.max_abs),
        "min_abs": extrema.map(|e| e.min_abs),
    }))
}
