//! Status by area, so that "no errors" is not read as "verified".
use crate::{Basis, Document, Severity, ValidationReport};
use serde::{Deserialize, Serialize};

/// Ordered from best to worst for a single check.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum CheckStatus {
    Passed,
    NeedsReview,
    Failed,
    /// Nothing was supplied, or what was supplied cannot be checked.
    NotEvaluated,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Checks {
    pub document_structure: CheckStatus,
    pub substance_identity: CheckStatus,
    pub composition: CheckStatus,
    pub properties: CheckStatus,
    pub ghs_classification: CheckStatus,
    pub regulatory: CheckStatus,
    pub provenance: CheckStatus,
}

impl Checks {
    pub fn all(&self) -> [CheckStatus; 7] {
        [
            self.document_structure,
            self.substance_identity,
            self.composition,
            self.properties,
            self.ghs_classification,
            self.regulatory,
            self.provenance,
        ]
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Review {
    /// `Passed` only if every check passed. Never `NotEvaluated`.
    pub status: CheckStatus,
    pub checks: Checks,
    #[serde(flatten)]
    pub report: ValidationReport,
}

#[derive(Clone, Copy, PartialEq)]
enum Area {
    Structure,
    Identity,
    Composition,
    Properties,
    Ghs,
    Regulatory,
    Provenance,
}

fn area(code: &str, path: &str) -> Area {
    match code {
        "invalid_cas"
        | "unresolved_identity"
        | "withheld_identity"
        | "product_cas_mixture"
        | "component_id" => return Area::Identity,
        "missing_source" | "broken_reference" | "source_metadata" | "later_source" => {
            return Area::Provenance;
        }
        "ghs_section_state" => return Area::Ghs,
        _ => {}
    }
    match path.split('.').next().unwrap_or("") {
        "composition" => Area::Composition,
        "properties" => Area::Properties,
        "ghs" => Area::Ghs,
        "regulations" => Area::Regulatory,
        _ => Area::Structure,
    }
}

fn status(report: &ValidationReport, wanted: Area, evaluable: bool) -> CheckStatus {
    let mut found = report
        .issues
        .iter()
        .filter(|i| area(&i.code, &i.path) == wanted);
    let mut warned = false;
    if found.any(|i| {
        warned |= i.severity == Severity::Warning;
        i.severity == Severity::Error
    }) {
        CheckStatus::Failed
    } else if !evaluable {
        CheckStatus::NotEvaluated
    } else if warned {
        CheckStatus::NeedsReview
    } else {
        CheckStatus::Passed
    }
}

fn summable(d: &Document) -> bool {
    let components = &d.composition.components;
    let basis: Option<Basis> = components.first().map(|c| c.concentration.basis);
    components
        .iter()
        .all(|c| Some(c.concentration.basis) == basis)
        && basis.is_some()
}

pub(crate) fn build(d: &Document, report: ValidationReport, unclassified: bool) -> Review {
    let has_properties = unclassified || !d.properties.is_empty();
    let has_components = !d.composition.components.is_empty();
    let checks = Checks {
        document_structure: status(&report, Area::Structure, true),
        substance_identity: status(&report, Area::Identity, has_components),
        composition: status(&report, Area::Composition, summable(d)),
        properties: status(&report, Area::Properties, has_properties),
        ghs_classification: status(&report, Area::Ghs, !d.ghs.is_empty()),
        regulatory: status(&report, Area::Regulatory, !d.regulations.is_empty()),
        provenance: status(&report, Area::Provenance, !d.sources.is_empty()),
    };
    let all = checks.all();
    let status = if !report.consistent || all.contains(&CheckStatus::Failed) {
        CheckStatus::Failed
    } else if all.iter().any(|&c| c != CheckStatus::Passed) || !report.issues.is_empty() {
        CheckStatus::NeedsReview
    } else {
        CheckStatus::Passed
    };
    Review {
        status,
        checks,
        report,
    }
}

impl Document {
    /// [`Document::validate`] with a status for each area.
    pub fn review(&self) -> Review {
        build(self, self.validate(), false)
    }
}
