//! Per-area diagnostics on top of [`Document::validate`], which is unchanged.
//!
//! `Passed` means only that the consistency checks implemented here passed for
//! that area. Nothing is verified against an outside source.

use crate::{
    Basis, Document, InformationState, Issue, Reference, Severity, Subject, ValueKind,
    concentration::decimal,
};
use chemilva_core::Date;
use chemilva_ghs::{Classification, ClassificationState};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum Outcome {
    Passed,
    NeedsReview,
    Failed,
    NotEvaluated,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum Area {
    Structure,
    Identity,
    Composition,
    Properties,
    Ghs,
    Regulatory,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum Level {
    Error,
    Warning,
    Info,
}

/// One reason. `code` is stable; `message` wording is not.
#[derive(Debug, Clone, Serialize)]
#[non_exhaustive]
pub struct Finding {
    pub area: Area,
    pub code: String,
    pub path: String,
    pub level: Level,
    pub message: String,
    /// Source ids and locators cited at `path`, when the document supplies them.
    pub references: Vec<Reference>,
}

#[derive(Debug, Clone, Serialize)]
#[non_exhaustive]
pub struct Check {
    pub area: Area,
    pub outcome: Outcome,
    /// Why the area was not evaluated, or the codes of its errors and warnings.
    pub reasons: Vec<String>,
}

#[derive(Debug, Clone, Serialize)]
#[non_exhaustive]
pub struct DetailedReport {
    pub outcome: Outcome,
    /// Always `not_performed`: claims are checked only against the document itself.
    pub external_verification: &'static str,
    pub jurisdiction: String,
    /// The document's issue date, the basis date for dated claims.
    pub as_of: Date,
    pub checks: Vec<Check>,
    pub findings: Vec<Finding>,
}

const AREAS: [Area; 6] = [
    Area::Structure,
    Area::Identity,
    Area::Composition,
    Area::Properties,
    Area::Ghs,
    Area::Regulatory,
];
const FULL: u64 = 100_000_000_000;

impl Document {
    /// Explain the consistency of each area, treating missing evidence as not
    /// yet established rather than as success.
    pub fn validate_detailed(&self) -> DetailedReport {
        let mut d = Diagnosis {
            doc: self,
            findings: Vec::new(),
        };
        d.legacy();
        d.sections();
        d.identity();
        d.composition();
        d.ghs();
        d.regulations();
        d.finish()
    }
}

struct Diagnosis<'a> {
    doc: &'a Document,
    findings: Vec<Finding>,
}

impl Diagnosis<'_> {
    fn add(&mut self, area: Area, level: Level, code: &str, path: &str, message: &str) {
        let references = self.references(path);
        self.findings.push(Finding {
            area,
            code: code.into(),
            path: path.into(),
            level,
            message: message.into(),
            references,
        });
    }

    fn references(&self, path: &str) -> Vec<Reference> {
        let d = self.doc;
        let mut parts = path.splitn(3, '.');
        let (head, second, third) = (parts.next(), parts.next(), parts.next());
        let found = match (head, second) {
            (Some("sections"), Some(n)) => d
                .sections
                .iter()
                .find(|s| s.number.to_string() == n)
                .map(|s| &s.references),
            (Some("composition"), Some("components")) => d
                .composition
                .components
                .iter()
                .find(|c| Some(c.id.as_str()) == third)
                .map(|c| &c.references),
            (Some("properties"), Some(i)) => i
                .parse::<usize>()
                .ok()
                .and_then(|i| d.properties.get(i))
                .map(|p| &p.references),
            (Some("regulations"), Some(i)) => i
                .parse::<usize>()
                .ok()
                .and_then(|i| d.regulations.get(i))
                .map(|c| &c.references),
            _ => None,
        };
        found.cloned().unwrap_or_default()
    }

    /// Every finding of the unchanged report, except those this module decides
    /// itself: composition totals (exact decimals), empty compositions and GHS
    /// wording conflicts.
    fn legacy(&mut self) {
        for Issue {
            severity,
            code,
            path,
            message,
        } in self.doc.validate().issues
        {
            if matches!(
                code.as_str(),
                "composition_total" | "composition_basis" | "empty_composition" | "ghs_conflict"
            ) {
                continue;
            }
            let area = area_of(&code, &path);
            let level = match severity {
                Severity::Error => Level::Error,
                Severity::Warning => Level::Warning,
            };
            self.add(area, level, &code, &path, &message);
        }
    }

    fn sections(&mut self) {
        let numbers: Vec<u8> = self.doc.sections.iter().map(|s| s.number).collect();
        let mut seen = HashSet::new();
        for &n in &numbers {
            let path = format!("sections.{n}");
            if !(1..=16).contains(&n) {
                self.add(
                    Area::Structure,
                    Level::Error,
                    "section_unknown",
                    &path,
                    "no such section",
                );
            } else if !seen.insert(n) {
                self.add(
                    Area::Structure,
                    Level::Error,
                    "section_duplicate",
                    &path,
                    "section repeated",
                );
            }
        }
        for n in (1..=16).filter(|n| !seen.contains(n)) {
            self.add(
                Area::Structure,
                Level::Error,
                "section_missing",
                &format!("sections.{n}"),
                "required section is absent",
            );
        }
        if numbers.windows(2).any(|w| w[0] > w[1]) {
            self.add(
                Area::Structure,
                Level::Error,
                "section_order",
                "sections",
                "sections are out of order",
            );
        }
    }

    fn identity(&mut self) {
        for c in &self.doc.composition.components {
            if c.cas.is_none() && !c.identity_note.trim().is_empty() {
                self.add(
                    Area::Identity,
                    Level::Warning,
                    "identity_not_disclosed",
                    &format!("composition.components.{}", c.id),
                    "component has no CAS number; the stated reason is not verified",
                );
            }
        }
    }

    fn composition(&mut self) {
        let composition = &self.doc.composition;
        let components = &composition.components;
        let warn_or_fail = |this: &mut Self, level, code: &str, message: &str| {
            this.add(Area::Composition, level, code, "composition", message)
        };
        if components.is_empty() {
            if composition.complete {
                warn_or_fail(
                    self,
                    Level::Error,
                    "empty_complete_composition",
                    "a composition declared complete lists no component",
                );
            } else {
                warn_or_fail(
                    self,
                    Level::Warning,
                    "composition_not_disclosed",
                    "no component is disclosed; this does not mean nonhazardous",
                );
            }
            return;
        }
        let basis: Basis = components[0].concentration.basis;
        if components.iter().any(|c| c.concentration.basis != basis) {
            warn_or_fail(
                self,
                Level::Warning,
                "composition_total_not_evaluated",
                "mass, volume and mole percentages are not summed",
            );
            return;
        }
        let (mut low, mut high) = (0u64, 0u64);
        for c in components {
            match (units(c.concentration.min), units(c.concentration.max)) {
                (Some(min), Some(max)) if min <= max => {
                    low = low.saturating_add(min);
                    high = high.saturating_add(max);
                }
                _ => {
                    // The legacy range check reports negatives and reversed
                    // bounds; excess precision only reaches here from code.
                    warn_or_fail(
                        self,
                        Level::Error,
                        "composition_total_not_evaluated",
                        "a percentage is invalid or has more than nine decimals",
                    );
                    return;
                }
            }
        }
        if low > FULL {
            warn_or_fail(
                self,
                Level::Error,
                "composition_total_over",
                "lower bounds add up to more than 100 percent",
            );
        }
        if composition.complete && high < FULL {
            warn_or_fail(
                self,
                Level::Error,
                "composition_total_under",
                "upper bounds of a complete composition add up to less than 100 percent",
            );
        }
    }

    fn ghs(&mut self) {
        let mut seen: HashMap<(&Subject, &str), &Classification> = HashMap::new();
        for (i, h) in self.doc.ghs.iter().enumerate() {
            let path = format!("ghs.{i}");
            for c in &h.record.classifications {
                let comparable = matches!(
                    c.state,
                    ClassificationState::Classified
                        | ClassificationState::NotClassified
                        | ClassificationState::OutOfScope
                );
                if !comparable {
                    self.add(
                        Area::Ghs,
                        Level::Warning,
                        "ghs_not_comparable",
                        &path,
                        &format!("{}: source states no comparable classification", c.endpoint),
                    );
                }
                let Some(first) = seen.insert((&h.subject, &c.endpoint), c) else {
                    continue;
                };
                let (level, code) = if fold(&first.raw) != fold(&c.raw) {
                    (Level::Warning, "ghs_conflict")
                } else if first.classified_in != c.classified_in {
                    (Level::Warning, "ghs_condition_missing")
                } else if first.raw != c.raw {
                    (Level::Info, "ghs_notation_variant")
                } else {
                    continue;
                };
                self.add(
                    Area::Ghs,
                    level,
                    code,
                    &path,
                    &format!("{}: '{}' and '{}'", c.endpoint, first.raw, c.raw),
                );
            }
        }
    }

    fn regulations(&mut self) {
        use chemilva_regulatory::Status::{InsufficientInformation, NeedsReview};
        for (i, c) in self.doc.regulations.iter().enumerate() {
            if matches!(c.status, NeedsReview | InsufficientInformation) {
                self.add(
                    Area::Regulatory,
                    Level::Warning,
                    "regulatory_claim_unresolved",
                    &format!("regulations.{i}"),
                    "the supplied claim is itself unresolved",
                );
            }
        }
    }

    /// Why an area has nothing to check, if so.
    fn not_evaluated(&self, area: Area) -> Option<&'static str> {
        let d = self.doc;
        let declared_not_applicable = |range: &[u8]| {
            let mut sections = d
                .sections
                .iter()
                .filter(|s| range.contains(&s.number))
                .peekable();
            sections.peek().is_some()
                && sections.all(|s| s.state == InformationState::NotApplicable)
        };
        let reason = |range: &[u8], absent| {
            Some(if declared_not_applicable(range) {
                "declared_not_applicable"
            } else {
                absent
            })
        };
        match area {
            Area::Structure | Area::Composition => None,
            Area::Identity => (d.product.cas.is_none() && d.composition.components.is_empty())
                .then_some("no_identifier"),
            Area::Properties => d
                .properties
                .iter()
                .all(|p| p.kind == ValueKind::NotAvailable)
                .then(|| reason(&[8, 9, 10, 11, 12], "no_property_values"))
                .flatten(),
            Area::Ghs => d
                .ghs
                .is_empty()
                .then(|| reason(&[2], "no_ghs_evidence"))
                .flatten(),
            Area::Regulatory => d
                .regulations
                .is_empty()
                .then(|| reason(&[15], "no_regulatory_claims"))
                .flatten(),
        }
    }

    fn finish(self) -> DetailedReport {
        let checks: Vec<Check> = AREAS
            .iter()
            .map(|&area| {
                let of = |level| {
                    self.findings
                        .iter()
                        .filter(move |f| f.area == area && f.level == level)
                };
                let codes = |level| of(level).map(|f| f.code.clone()).collect::<Vec<_>>();
                let mut reasons = codes(Level::Error);
                let outcome = if !reasons.is_empty() {
                    reasons.extend(codes(Level::Warning));
                    Outcome::Failed
                } else if let Some(reason) = self.not_evaluated(area) {
                    reasons.push(reason.into());
                    Outcome::NotEvaluated
                } else {
                    reasons = codes(Level::Warning);
                    if reasons.is_empty() {
                        Outcome::Passed
                    } else {
                        Outcome::NeedsReview
                    }
                };
                reasons.dedup();
                Check {
                    area,
                    outcome,
                    reasons,
                }
            })
            .collect();
        let all = |o| checks.iter().all(|c| c.outcome == o);
        let outcome = if checks.iter().any(|c| c.outcome == Outcome::Failed) {
            Outcome::Failed
        } else if all(Outcome::Passed) {
            Outcome::Passed
        } else if all(Outcome::NotEvaluated) {
            Outcome::NotEvaluated
        } else {
            Outcome::NeedsReview
        };
        DetailedReport {
            outcome,
            external_verification: "not_performed",
            jurisdiction: self.doc.jurisdiction.clone(),
            as_of: self.doc.issued_on.clone(),
            checks,
            findings: self.findings,
        }
    }
}

fn area_of(code: &str, path: &str) -> Area {
    if code.starts_with("ghs") || path.starts_with("ghs") || code.starts_with("product_class") {
        Area::Ghs
    } else if code.starts_with("regulatory")
        || code == "unverified_regulatory_claim"
        || path.starts_with("regulations")
    {
        Area::Regulatory
    } else if path.starts_with("properties") {
        Area::Properties
    } else if path.ends_with(".cas")
        || matches!(
            code,
            "invalid_cas" | "unresolved_identity" | "component_id" | "product_cas_mixture"
        )
        || (code == "required" && path.starts_with("composition"))
    {
        Area::Identity
    } else if path.starts_with("composition") {
        Area::Composition
    } else {
        Area::Structure
    }
}

/// Percent as exact 1e-9 units; `None` outside [0, 100] or beyond nine decimals.
fn units(value: f64) -> Option<u64> {
    let text = decimal(value).ok()?;
    let (whole, fraction) = text.split_once('.').unwrap_or((&text, ""));
    let whole: u64 = whole.parse().ok()?;
    let fraction: u64 = format!("{fraction:0<9}").parse().ok()?;
    (whole <= 100).then_some(whole * 1_000_000_000 + fraction)
}

/// Wording treated as the same classification: full-width digits and outer space.
fn fold(raw: &str) -> String {
    raw.trim()
        .chars()
        .map(|c| match c {
            '０'..='９' => char::from_u32(c as u32 - 0xFEE0).unwrap_or(c),
            _ => c,
        })
        .collect()
}
