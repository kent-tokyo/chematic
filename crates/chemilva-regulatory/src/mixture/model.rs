use super::Percent;
use crate::{
    Date, Source, Status,
    registry::{Law, Period},
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Evidence {
    pub source_id: String,
    pub locator: String,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Truth {
    Yes,
    No,
    Unknown,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Form {
    Parent,
    Salt,
    Hydrate,
    Isomer,
    Unknown,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Basis {
    MassPercent,
    VolumePercent,
    MolePercent,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Interval {
    pub min: Percent,
    pub max: Percent,
}
impl Interval {
    pub(super) fn zero() -> Self {
        Self {
            min: Percent::zero(),
            max: Percent::zero(),
        }
    }
    /// 0 to 100 percent: nothing is known about the amount.
    pub(super) fn unknown() -> Self {
        Self {
            min: Percent::zero(),
            max: Percent::full(),
        }
    }
    /// Sums of the lower and upper bounds, in `Percent` units.
    pub(super) fn totals<'a>(intervals: impl Iterator<Item = &'a Interval>) -> (u128, u128) {
        intervals.fold((0, 0), |(low, high), i| {
            (low + u128::from(i.min.0), high + u128::from(i.max.0))
        })
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Target {
    Cas { cas: String },
    Group { id: String },
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Threshold {
    pub value: Percent,
    pub inclusive: bool,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Rule {
    pub id: String,
    pub law: Law,
    pub title: String,
    pub target: Target,
    /// Explicitly included forms. Parent identity never implies salt/hydrate/isomer scope.
    pub forms: Vec<Form>,
    pub threshold: Threshold,
    pub basis: Basis,
    /// Optional element-equivalent or other declared conversion basis.
    pub conversion_basis: Option<String>,
    pub effective: Period,
    /// All required facts must be yes. Any exempting fact yes makes this rule inapplicable.
    pub required_facts: Vec<String>,
    pub exemptions: Vec<String>,
    /// Retain legal limitations that are not represented as Boolean facts.
    pub manual_review: bool,
    pub notes: String,
    pub references: Vec<Evidence>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RuleSet {
    pub schema_version: u32,
    pub id: String,
    pub coverage: Period,
    /// Verified currency bound, separate from per-rule enactment/effective dates.
    pub verified_through: Date,
    pub sources: BTreeMap<String, Source>,
    pub rules: Vec<Rule>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Membership {
    pub group_id: String,
    pub state: Truth,
    pub references: Vec<Evidence>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Relationship {
    pub parent_cas: String,
    pub form: Form,
    pub state: Truth,
    pub references: Vec<Evidence>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Conversion {
    pub basis: String,
    /// Exact nonnegative factor <=1; bounding division rounds outward.
    pub numerator: u64,
    pub denominator: u64,
    pub references: Vec<Evidence>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Component {
    pub id: String,
    pub name: String,
    pub cas: Option<String>,
    pub form: Form,
    pub concentration: Option<Interval>,
    pub basis: Basis,
    pub memberships: Vec<Membership>,
    pub relationships: Vec<Relationship>,
    pub conversions: Vec<Conversion>,
    pub references: Vec<Evidence>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Fact {
    pub key: String,
    pub state: Truth,
    pub references: Vec<Evidence>,
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mixture {
    pub id: String,
    /// Supplied composition and facts are asserted for this date only.
    pub as_of: Date,
    pub composition_complete: bool,
    pub components: Vec<Component>,
    pub facts: Vec<Fact>,
    pub sources: BTreeMap<String, Source>,
}
#[derive(Debug, Clone, Serialize)]
pub struct Contribution {
    pub component_id: String,
    pub interval: Interval,
    pub uncertain: bool,
    pub reasons: Vec<String>,
    pub references: Vec<Evidence>,
}
#[derive(Debug, Clone, Serialize)]
pub struct Assessment {
    pub rule_id: String,
    pub rule: Rule,
    pub law: Law,
    pub status: Status,
    pub total: Interval,
    pub basis: Basis,
    pub conversion_basis: Option<String>,
    pub threshold: Threshold,
    pub reasons: Vec<String>,
    pub contributions: Vec<Contribution>,
}
#[derive(Debug, Clone, Serialize)]
pub struct Report {
    pub mixture_id: String,
    pub ruleset_id: String,
    pub as_of: Date,
    /// Conclusions are per supplied rule only, never universal legal clearance.
    pub assessments: Vec<Assessment>,
    pub rule_sources: BTreeMap<String, Source>,
    pub input_sources: BTreeMap<String, Source>,
    pub facts: Vec<Fact>,
}
