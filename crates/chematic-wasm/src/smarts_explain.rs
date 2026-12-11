//! SMARTS mismatch explanation bindings.

use crate::{MolHandle, enforce_wasm_input_len, enforce_wasm_molecule_size};
use wasm_bindgen::prelude::*;

/// Largest per-search visit budget accepted from JavaScript.
const WASM_MAX_EXPLAIN_VISITS: u64 = 1_000_000;
/// Largest number of searches accepted from JavaScript.
const WASM_MAX_EXPLAIN_ATTEMPTS: usize = 4096;

#[derive(serde::Deserialize)]
#[serde(default, deny_unknown_fields, rename_all = "camelCase")]
struct ExplainOptions {
    use_chirality: bool,
    use_isotopes: bool,
    max_relaxed_conditions: usize,
    max_attempts: usize,
    visit_budget: u64,
}

impl Default for ExplainOptions {
    fn default() -> Self {
        Self {
            use_chirality: false,
            use_isotopes: true,
            max_relaxed_conditions: 3,
            max_attempts: WASM_MAX_EXPLAIN_ATTEMPTS,
            visit_budget: WASM_MAX_EXPLAIN_VISITS,
        }
    }
}

fn explain(
    smarts: &str,
    mol: &MolHandle,
    config_json: &str,
) -> Result<chematic_smarts::SubstructureExplanation, JsValue> {
    enforce_wasm_input_len("SMARTS", smarts)?;
    enforce_wasm_input_len("explain config", config_json)?;
    enforce_wasm_molecule_size(&mol.inner)?;
    let options: ExplainOptions = if config_json.trim().is_empty() {
        ExplainOptions::default()
    } else {
        serde_json::from_str(config_json).map_err(|e| JsValue::from_str(&e.to_string()))?
    };
    let config = chematic_smarts::ExplainConfig {
        match_config: chematic_smarts::MatchConfig {
            use_chirality: options.use_chirality,
            use_isotopes: options.use_isotopes,
            ..Default::default()
        },
        max_relaxed_conditions: options.max_relaxed_conditions,
        max_attempts: options.max_attempts.min(WASM_MAX_EXPLAIN_ATTEMPTS),
        attempt_visit_budget: options.visit_budget.min(WASM_MAX_EXPLAIN_VISITS),
        ..Default::default()
    };
    chematic_smarts::explain_smarts(smarts, &mol.inner, &config)
        .map_err(|e| JsValue::from_str(&format!("invalid SMARTS '{smarts}': {e}")))
}

/// Explain why `smarts` does or does not match `mol`, as JSON (the same
/// document as Python `Mol.explain_substructure(...).to_json()` and the CLI
/// `substructure --explain` `explanation` object).
///
/// `config_json` takes `useChirality`, `useIsotopes`,
/// `maxRelaxedConditions` (1-3), `maxAttempts` (at most 4096) and
/// `visitBudget` (at most 1,000,000 per search); pass `"{}"` for defaults.
#[wasm_bindgen]
pub fn explain_substructure_json(
    smarts: &str,
    mol: &MolHandle,
    config_json: &str,
) -> Result<String, JsValue> {
    Ok(explain(smarts, mol, config_json)?.to_json())
}

/// SVG of `mol` for [`explain_substructure_json`]: atoms and bonds where a
/// dropped condition failed are red, the rest of the embedding green, with
/// atom indices shown.
#[wasm_bindgen]
pub fn explain_substructure_svg(
    smarts: &str,
    mol: &MolHandle,
    config_json: &str,
) -> Result<String, JsValue> {
    let h = explain(smarts, mol, config_json)?.highlight();
    Ok(chematic_mol::smarts_explain_svg::explanation_svg(
        &mol.inner,
        &h.failed_atoms,
        &h.failed_bonds,
        &h.matched_atoms,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn explains_and_draws() {
        let mol = crate::mol_depict::parse_smiles("c1ccccc1").unwrap();
        let json = explain_substructure_json("[C]", &mol, "{}").unwrap();
        let value: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(value["status"], "explained");
        assert_eq!(value["causes"][0]["alternative_smarts"], "[c]");
        let svg = explain_substructure_svg("[C]", &mol, "").unwrap();
        assert!(svg.contains("<svg"));
    }
}
