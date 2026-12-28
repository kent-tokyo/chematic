//! All components against the Japanese lists, with published thresholds.
use super::identity::LAWS;
use crate::{Basis, Component, Designation, Error, StructuredDocument};
use chematic_regulatory::mixture::{RuleSet, Target};
use chematic_regulatory::{Catalog, Date, Identifier, registry::Law, registry::Registry};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;
use std::sync::OnceLock;

/// Where the concentration range lies against a published threshold.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum ThresholdResult {
    AtOrAbove,
    Below,
    Straddles,
    /// No readable threshold, or the basis is not mass percent.
    Unknown,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Hit {
    pub component_id: String,
    pub law: Law,
    pub legal_name: String,
    pub designation: String,
    pub threshold_percent: Option<String>,
    pub threshold: ThresholdResult,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Finding {
    pub code: String,
    pub law: Law,
    pub component_id: Option<String>,
    pub message: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct ScreeningReport {
    pub as_of: Date,
    pub hits: Vec<Hit>,
    /// Differences between these hits and section 15.
    pub findings: Vec<Finding>,
    /// Components without a CAS number; they were not screened.
    pub unscreened: Vec<String>,
    /// Limits reported by the sources, e.g. `jp_ishl:outside_snapshot_period`.
    pub limitations: BTreeSet<String>,
}

fn against(c: &Component, threshold: f64, inclusive: bool) -> ThresholdResult {
    if c.concentration.basis != Basis::MassPercent {
        return ThresholdResult::Unknown;
    }
    let reaches = |v: f64| v > threshold || (inclusive && v == threshold);
    if reaches(c.concentration.min) {
        ThresholdResult::AtOrAbove
    } else if reaches(c.concentration.max) {
        ThresholdResult::Straddles
    } else {
        ThresholdResult::Below
    }
}

fn published(c: &Component, raw: Option<&String>) -> ThresholdResult {
    raw.and_then(|t| t.parse::<f64>().ok())
        .map_or(ThresholdResult::Unknown, |t| against(c, t, true))
}

/// The wire name of a unit enum such as a law or a reason.
fn wire<T: Serialize>(value: &T) -> String {
    match serde_json::to_value(value) {
        Ok(serde_json::Value::String(s)) => s,
        _ => String::new(),
    }
}

fn note<T: Serialize>(law: Law, reasons: &[T], out: &mut ScreeningReport) {
    let law = wire(&law);
    for reason in reasons.iter().map(wire) {
        if reason != "source_list_match" && reason != "not_in_source_list" {
            out.limitations.insert(format!("{law}:{reason}"));
        }
    }
}

/// The bundled product rules, parsed once per process.
fn product_rules() -> Result<&'static RuleSet, Error> {
    static RULES: OnceLock<Result<RuleSet, Error>> = OnceLock::new();
    RULES
        .get_or_init(RuleSet::japan_prtr)
        .as_ref()
        .map_err(Clone::clone)
}

fn prtr(c: &Component, cas: &str, out: &mut ScreeningReport) -> Result<(), Error> {
    let result = Catalog::japan()?.lookup(&Identifier::Cas(cas.into()), "JP", &out.as_of)?;
    note(Law::JpPrtr, &result.reasons, out);
    let rules = product_rules()?;
    let direct = rules.rules.iter().find(|r| {
        matches!(&r.target, Target::Cas { cas: target } if target == cas)
            && r.effective.contains(&out.as_of)
    });
    for row in result.matches {
        for d in row.designations {
            let threshold = direct.and_then(|r| {
                let value = r.threshold.value.to_string();
                Some((value.parse::<f64>().ok()?, r.threshold.inclusive, value))
            });
            out.hits.push(Hit {
                component_id: c.id.clone(),
                law: Law::JpPrtr,
                legal_name: d.legal_name,
                designation: format!("{:?} {}", d.category, d.management_number),
                threshold_percent: threshold.as_ref().map(|t| t.2.clone()),
                threshold: threshold.map_or(ThresholdResult::Unknown, |t| against(c, t.0, t.1)),
            });
        }
    }
    Ok(())
}

fn registry(c: &Component, cas: &str, out: &mut ScreeningReport) -> Result<(), Error> {
    for law in LAWS {
        let query = Identifier::Cas(cas.into());
        let result = Registry::japan()?.lookup(&query, law, &out.as_of)?;
        note(law, &result.reasons, out);
        for m in result.matches {
            let raw = m.entry.codes.get("sds_threshold_percent_raw");
            out.hits.push(Hit {
                component_id: c.id.clone(),
                law,
                legal_name: m.entry.legal_name,
                designation: m.entry.designation,
                threshold_percent: raw.cloned(),
                threshold: published(c, raw),
            });
        }
    }
    Ok(())
}

fn statement_covers(s: &Designation, law: Law, component_id: &str) -> bool {
    s.law == law
        && s.component_id
            .as_deref()
            .is_none_or(|id| id == component_id)
}

fn section_15(d: &StructuredDocument, out: &mut ScreeningReport) {
    let statements = &d.details.designations;
    let mut findings = Vec::new();
    let mut add = |code: &str, law, component_id: Option<String>, message: String| {
        findings.push(Finding {
            code: code.into(),
            law,
            component_id,
            message,
        });
    };
    let mut seen = BTreeSet::new();
    for hit in out
        .hits
        .iter()
        .filter(|h| h.threshold != ThresholdResult::Below)
    {
        let id = &hit.component_id;
        if !seen.insert((id, format!("{:?}", hit.law))) {
            continue;
        }
        let covering: Vec<_> = statements
            .iter()
            .filter(|s| statement_covers(s, hit.law, id))
            .collect();
        let (code, what) = if covering.is_empty() {
            ("designation_not_stated", "section 15 says nothing about")
        } else if covering.iter().all(|s| !s.listed) {
            ("designation_contradicted", "section 15 says not listed for")
        } else {
            continue;
        };
        let message = format!("{what} a list hit: {}", hit.legal_name);
        add(code, hit.law, Some(id.clone()), message);
    }
    for s in statements.iter().filter(|s| s.listed) {
        let supported = out
            .hits
            .iter()
            .any(|h| statement_covers(s, h.law, &h.component_id));
        if !supported {
            let message = format!("no list hit supports: {}", s.designation);
            add(
                "designation_unsupported",
                s.law,
                s.component_id.clone(),
                message,
            );
        }
    }
    out.findings = findings;
}

/// Screen every component against 化管法, 安衛法, 毒劇法 and 化審法 by CAS
/// number. Group designations, salts and exemptions are not evaluated, and an
/// absent hit does not mean that a law does not apply.
pub fn screen(document: &StructuredDocument, as_of: &Date) -> Result<ScreeningReport, Error> {
    let mut out = ScreeningReport {
        as_of: as_of.clone(),
        hits: Vec::new(),
        findings: Vec::new(),
        unscreened: Vec::new(),
        limitations: BTreeSet::new(),
    };
    for c in &document.document.composition.components {
        match c
            .cas
            .as_deref()
            .filter(|c| chematic_resolver::is_valid_cas(c))
        {
            Some(cas) => {
                prtr(c, cas, &mut out)?;
                registry(c, cas, &mut out)?;
            }
            None => out.unscreened.push(c.id.clone()),
        }
    }
    section_15(document, &mut out);
    Ok(out)
}
