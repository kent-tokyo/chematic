use pyo3::{exceptions::PyValueError, prelude::*};

#[pyfunction]
#[pyo3(signature = (mixture_json, as_of, rules_json=None))]
fn _mixture_evaluate_json(
    mixture_json: &str,
    as_of: &str,
    rules_json: Option<&str>,
) -> PyResult<String> {
    use chemilva_regulatory::mixture::{Mixture, RuleSet};
    let run = || {
        let rules = if let Some(s) = rules_json {
            RuleSet::from_json(s)?
        } else {
            RuleSet::japan_prtr()?
        };
        let m = Mixture::from_json(mixture_json)?;
        serde_json::to_string(&rules.evaluate(&m, &as_of.parse()?)?)
            .map_err(|e| chemilva_regulatory::Error(e.to_string()))
    };
    run().map_err(|e: chemilva_regulatory::Error| PyValueError::new_err(e.to_string()))
}
pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_mixture_evaluate_json, m)?)
}
