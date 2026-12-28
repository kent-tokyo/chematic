//! Date, source, identifier and error types shared by the Chemilva crates.
#![forbid(unsafe_code)]

mod date;
pub use date::Date;
use serde::{Deserialize, Serialize};
use std::fmt;

/// Invalid input or snapshot. An absent source-list hit is a normal result.
#[derive(Debug, Clone)]
pub struct Error(pub String);
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for Error {}

/// Source and processing provenance, retained in every lookup result.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Source {
    pub publisher: String,
    pub title: String,
    pub url: String,
    pub download_url: String,
    pub terms_url: String,
    pub retrieved_on: Date,
    /// SHA-256 of the original workbook, not of the transformed JSON.
    pub sha256: String,
    pub attribution: String,
    pub transformation: String,
}

/// Exact CAS, substance-name or legal-designation-name query. Multiple fields
/// are deliberately not combined: resolve identity before screening.
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Identifier {
    Cas(String),
    Name(String),
}
