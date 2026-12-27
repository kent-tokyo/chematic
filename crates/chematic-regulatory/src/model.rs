use crate::Date;
use serde::{Deserialize, Serialize};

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

/// Designation category as reported by NITE, not a hazard classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Category {
    ClassI,
    SpecifiedClassI,
    #[serde(rename = "class_ii")]
    ClassII,
}

/// One source-reported association. Never infer it from a name or structure.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Designation {
    pub management_number: String,
    pub category: Category,
    pub ordinance_number: String,
    pub legal_name: String,
    /// Unmodified source conditions, including element-conversion notes.
    pub notes: String,
}

/// One CHRIP substance, including every reported designation.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Substance {
    pub chrip_id: String,
    pub cas: Option<String>,
    pub name: String,
    pub cas_identity_note: String,
    pub designations: Vec<Designation>,
    /// One-based workbook row (including the header).
    pub source_row: usize,
}

/// One immutable edition of a regulatory list. Older snapshots can be loaded
/// explicitly; there is no hidden network refresh or substitution of today's data.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Snapshot {
    pub schema_version: u32,
    pub id: String,
    pub jurisdiction: String,
    pub law: String,
    pub amendment: String,
    /// This list edition starts here; this is not per-substance legal history.
    pub effective_from: Date,
    /// Last date covered by this snapshot (inclusive), not a promise of currency.
    pub covered_through: Date,
    pub source: Source,
    pub substances: Vec<Substance>,
}

/// Product-level applicability. List-screening implementations only
/// emit NeedsReview or InsufficientInformation. Positive/negative conclusions
/// are available separately through reviewed scope/composition/exemption rules
/// in the mixture module; they apply only to each supplied rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    Applicable,
    NotApplicable,
    NeedsReview,
    InsufficientInformation,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Reason {
    SourceListMatch,
    ConditionsNotEvaluated,
    NotInSourceList,
    AmbiguousName,
    OutsideSnapshotPeriod,
    UnsupportedJurisdiction,
}

/// Exact CAS, substance-name or legal-designation-name query. Multiple fields
/// are deliberately not combined: resolve identity before screening.
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Identifier {
    Cas(String),
    Name(String),
}

/// Source-list match and unresolved product applicability are separate facts.
#[derive(Debug, Clone, Serialize)]
pub struct LookupResult {
    pub query: Identifier,
    pub jurisdiction: String,
    pub as_of: Date,
    pub snapshot_id: String,
    pub effective_from: Date,
    pub covered_through: Date,
    pub status: Status,
    pub reasons: Vec<Reason>,
    pub matches: Vec<Substance>,
    pub sources: Vec<Source>,
}
