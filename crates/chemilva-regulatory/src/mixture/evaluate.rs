use super::*;
use crate::{Date, Status};

pub(super) fn rule(rs: &RuleSet, r: &Rule, m: &Mixture, date: &Date) -> Assessment {
    let mut a = assess(rs, r, m, date);
    // After the last verification the calculation still runs, but it states no
    // conclusion.
    if date > &rs.verified_through && rs.coverage.contains(date) && r.effective.contains(date) {
        a.status = match a.status {
            Status::Applicable => Status::NeedsReview,
            Status::NotApplicable => Status::InsufficientInformation,
            other => other,
        };
        a.reasons.push("outside_verified_rule_period".into());
    }
    a
}

fn assess(rs: &RuleSet, r: &Rule, m: &Mixture, date: &Date) -> Assessment {
    let mut a = Assessment {
        rule_id: r.id.clone(),
        rule: r.clone(),
        law: r.law,
        status: Status::InsufficientInformation,
        total: Interval {
            min: Percent::zero(),
            max: Percent::zero(),
        },
        basis: r.basis,
        conversion_basis: r.conversion_basis.clone(),
        threshold: r.threshold.clone(),
        reasons: Vec::new(),
        contributions: Vec::new(),
    };
    if &m.as_of != date {
        a.reasons.push("input_facts_date_mismatch".into());
        return a;
    }
    if !rs.coverage.contains(date) || !r.effective.contains(date) {
        a.reasons.push("outside_verified_rule_period".into());
        return a;
    }
    let (excluded, unknown_fact, conflict_fact) = conditions(r, m, &mut a.reasons);
    if excluded {
        a.status = Status::NotApplicable;
        return a;
    }
    let mut unknown = false;
    let mut conflict = conflict_fact;
    for c in &m.components {
        let (v, clash) = contribution(c, r);
        unknown |= v.uncertain;
        conflict |= clash;
        a.contributions.push(v);
    }
    if !m.composition_complete {
        unknown = true;
        a.contributions.push(Contribution {
            component_id: "<unlisted material>".into(),
            interval: Interval {
                min: Percent::zero(),
                max: Percent::full(),
            },
            uncertain: true,
            reasons: vec!["incomplete_composition".into()],
            references: Vec::new(),
        });
    }
    let low: u128 = a
        .contributions
        .iter()
        .map(|c| c.interval.min.0 as u128)
        .sum();
    let high: u128 = a
        .contributions
        .iter()
        .map(|c| c.interval.max.0 as u128)
        .sum();
    a.total = Interval {
        min: Percent(low.min(percent::FULL as u128) as u64),
        max: Percent(high.min(percent::FULL as u128) as u64),
    };
    let above = if r.threshold.inclusive {
        a.total.min >= r.threshold.value
    } else {
        a.total.min > r.threshold.value
    };
    let below = if r.threshold.inclusive {
        a.total.max < r.threshold.value
    } else {
        a.total.max <= r.threshold.value
    };
    a.status = decision(
        above,
        below,
        unknown || unknown_fact,
        conflict,
        r.manual_review,
        &mut a.reasons,
    );
    a
}
fn conditions(r: &Rule, m: &Mixture, reasons: &mut Vec<String>) -> (bool, bool, bool) {
    let mut missing = false;
    let mut clash = false;
    for (keys, exempt) in [(&r.required_facts, false), (&r.exemptions, true)] {
        for key in keys {
            let states: Vec<_> = m
                .facts
                .iter()
                .filter(|f| &f.key == key)
                .map(|f| f.state)
                .collect();
            let (value, conflict) = identity::consensus(&states);
            clash |= conflict;
            if (exempt && value == Truth::Yes) || (!exempt && value == Truth::No) {
                reasons.push(format!("reviewed_condition_excludes_rule:{key}"));
                return (true, missing, clash);
            }
            if value == Truth::Unknown {
                missing = true;
                reasons.push(format!("condition_unresolved:{key}"));
            }
        }
    }
    (false, missing, clash)
}
fn decision(
    above: bool,
    below: bool,
    unknown: bool,
    conflict: bool,
    manual: bool,
    reasons: &mut Vec<String>,
) -> Status {
    if conflict {
        reasons.push("conflicting_input_evidence".into());
        return Status::NeedsReview;
    }
    if below {
        reasons.push("entire_interval_below_rule_threshold".into());
        return Status::NotApplicable;
    }
    if unknown {
        reasons.push("missing_scope_concentration_basis_or_conditions".into());
        return Status::InsufficientInformation;
    }
    if manual {
        reasons.push("unmodelled_legal_conditions".into());
        return Status::NeedsReview;
    }
    if above {
        reasons.push("threshold_and_reviewed_conditions_satisfied".into());
        Status::Applicable
    } else {
        reasons.push("interval_crosses_rule_threshold".into());
        Status::NeedsReview
    }
}
fn contribution(c: &Component, r: &Rule) -> (Contribution, bool) {
    let (included, conflict) = identity::included(c, r);
    let mut v = Contribution {
        component_id: c.id.clone(),
        interval: Interval {
            min: Percent::zero(),
            max: Percent::zero(),
        },
        uncertain: false,
        reasons: Vec::new(),
        references: c.references.clone(),
    };
    for m in &c.memberships {
        v.references.extend(m.references.clone());
    }
    for m in &c.relationships {
        v.references.extend(m.references.clone());
    }
    if included == Truth::No {
        v.reasons.push("outside_explicit_rule_scope".into());
        return (v, conflict);
    }
    let i = c.concentration.clone().unwrap_or(Interval {
        min: Percent::zero(),
        max: Percent::full(),
    });
    v.interval = i;
    if c.concentration.is_none() || c.basis != r.basis {
        v.uncertain = true;
        v.interval = Interval {
            min: Percent::zero(),
            max: Percent::full(),
        };
        v.reasons
            .push("missing_concentration_or_incompatible_basis".into());
    }
    if included == Truth::Unknown {
        v.uncertain = true;
        v.interval.min = Percent::zero();
        v.reasons.push("unconfirmed_identity_or_form_scope".into());
    }
    convert(c, r, &mut v);
    (v, conflict)
}
fn convert(c: &Component, r: &Rule, v: &mut Contribution) {
    let Some(basis) = &r.conversion_basis else {
        return;
    };
    let Some(f) = c.conversions.iter().find(|f| &f.basis == basis) else {
        v.uncertain = true;
        v.interval.min = Percent::zero();
        v.reasons.push("missing_equivalent_mass_factor".into());
        return;
    };
    let denom = f.denominator as u128;
    let num = f.numerator as u128;
    v.interval.min = Percent((v.interval.min.0 as u128 * num / denom) as u64);
    v.interval.max = Percent((v.interval.max.0 as u128 * num).div_ceil(denom) as u64);
    v.references.extend(f.references.clone());
}
