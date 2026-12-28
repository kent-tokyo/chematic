//! Structured SDS interchange and offline consistency checks. This does not
//! generate safety advice, assess legal sufficiency or certify an SDS.
#![forbid(unsafe_code)]
mod concentration;
mod detailed;
mod mixture;
mod model;
mod validate;
pub use chemilva_core::Error;
pub use detailed::{Area, Check, DetailedReport, Finding, Level, Outcome};
pub use model::*;
use serde::{Deserialize, Serialize};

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

/// Useful when bindings only need a machine-readable report.
pub fn validate_json(json: &str) -> Result<String, Error> {
    serde_json::to_string(&Document::from_json(json)?.validate()).map_err(|e| Error(e.to_string()))
}
