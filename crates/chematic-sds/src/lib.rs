//! Structured SDS interchange and offline consistency checks. This does not
//! generate safety advice, assess legal sufficiency or certify an SDS.
#![forbid(unsafe_code)]
mod compare;
mod concentration;
mod matching;
mod mhlw;
mod mixture;
mod model;
mod properties;
mod quantity;
mod review;
mod structured;
mod validate;
pub use chematic_regulatory::Error;
pub use compare::{Change, ChangeArea, Diff, Impact, compare};
pub use matching::*;
pub use mhlw::*;
pub use model::*;
pub use properties::property_key;
pub use quantity::{QuantityComparison, compare_quantities};
pub use review::{CheckStatus, Checks, Review};
use serde::{Deserialize, Serialize};
pub use structured::*;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Severity {
    Error,
    Warning,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Issue {
    pub severity: Severity,
    pub code: String,
    pub path: String,
    pub message: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ValidationReport {
    /// True only for the structural/consistency checks implemented here.
    pub consistent: bool,
    pub issues: Vec<Issue>,
}

impl ValidationReport {
    fn add(&mut self, severity: Severity, code: &str, path: &str, message: &str) {
        if severity == Severity::Error {
            self.consistent = false;
        }
        self.issues.push(Issue {
            severity,
            code: code.into(),
            path: path.into(),
            message: message.into(),
        });
    }
}

impl Document {
    /// Parse drafts too; call `validate` to inspect all consistency findings.
    pub fn from_json(json: &str) -> Result<Self, Error> {
        serde_json::from_str(json).map_err(|e| Error(e.to_string()))
    }

    pub fn to_json(&self) -> Result<String, Error> {
        serde_json::to_string_pretty(self).map_err(|e| Error(e.to_string()))
    }

    pub fn validate(&self) -> ValidationReport {
        validate::document(self)
    }
}

/// The [`Review`] of a document as JSON: status, checks and the report fields.
pub fn validate_json(json: &str) -> Result<String, Error> {
    serde_json::to_string(&StructuredDocument::from_json(json)?.review())
        .map_err(|e| Error(e.to_string()))
}

/// The [`Diff`] between an earlier and a later document as JSON.
pub fn compare_json(old_json: &str, new_json: &str) -> Result<String, Error> {
    let old = StructuredDocument::from_json(old_json)?;
    let new = StructuredDocument::from_json(new_json)?;
    serde_json::to_string(&compare_structured(&old, &new)).map_err(|e| Error(e.to_string()))
}

/// Identity check and list screening of one document, as JSON.
pub fn screen_json(json: &str, as_of: &str) -> Result<String, Error> {
    let document = StructuredDocument::from_json(json)?;
    let as_of = as_of.parse()?;
    let result = serde_json::json!({
        "identity": check_identity(&document, &as_of, None)?,
        "screening": screen(&document, &as_of)?,
    });
    Ok(result.to_string())
}

/// Effect of revised lists on a JSON array of documents. `previous` and
/// `current` are registry snapshot arrays.
pub fn assess_changes_json(
    documents: &str,
    previous: &str,
    current: &str,
) -> Result<String, Error> {
    let changes = RuleChanges::from_json(previous, current)?;
    let documents: Vec<Box<serde_json::value::RawValue>> =
        serde_json::from_str(documents).map_err(|e| Error(e.to_string()))?;
    let mut affected = Vec::new();
    for document in documents {
        affected.extend(changes.affects(&StructuredDocument::from_json(document.get())?));
    }
    let result = serde_json::json!({
        "changes": changes.changes,
        "manual": changes.manual,
        "affected": affected,
    });
    Ok(result.to_string())
}
