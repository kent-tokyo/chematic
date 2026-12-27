//! Dated, sourced mixture rule evaluation with exact concentration boundaries.
//! All conclusions are conditional on supplied identities, facts and rule scope.
mod evaluate;
mod identity;
mod model;
mod percent;
mod validate;
use crate::{Date, Error};
pub use model::*;
pub use percent::Percent;

impl RuleSet {
    pub fn from_json(s: &str) -> Result<Self, Error> {
        let r: Self = serde_json::from_str(s).map_err(|e| Error(e.to_string()))?;
        validate::rules(&r)?;
        Ok(r)
    }
    pub fn evaluate(&self, m: &Mixture, date: &Date) -> Result<Report, Error> {
        validate::rules(self)?;
        validate::mixture(m)?;
        Ok(Report {
            mixture_id: m.id.clone(),
            ruleset_id: self.id.clone(),
            as_of: date.clone(),
            assessments: self
                .rules
                .iter()
                .map(|r| evaluate::rule(self, r, m, date))
                .collect(),
            rule_sources: self.sources.clone(),
            input_sources: m.sources.clone(),
            facts: m.facts.clone(),
        })
    }
}
impl Mixture {
    pub fn from_json(s: &str) -> Result<Self, Error> {
        let m: Self = serde_json::from_str(s).map_err(|e| Error(e.to_string()))?;
        validate::mixture(&m)?;
        Ok(m)
    }
}
pub fn evaluate_json(rules_json: &str, mixture_json: &str, as_of: &str) -> Result<String, Error> {
    let r = RuleSet::from_json(rules_json)?;
    let m = Mixture::from_json(mixture_json)?;
    serde_json::to_string(&r.evaluate(&m, &as_of.parse()?)?).map_err(|e| Error(e.to_string()))
}

impl RuleSet {
    /// Verified JP PRTR/SDS product rules. Membership, exclusions and equivalent
    /// mass factors remain caller-reviewed facts; no CAS-to-group inference.
    pub fn japan_prtr() -> Result<Self, Error> {
        Self::from_json(include_str!("../../data/mixture/jp-prtr-rules.json"))
    }
}
