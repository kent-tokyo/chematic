use chematic_regulatory::{Date, Source};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// These states must not be collapsed into a single "not hazardous" value.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ClassificationState {
    Classified,
    NotClassified,
    OutOfScope,
    InsufficientData,
    NotProvided,
    Unrecognized,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Statement {
    /// Published code, including combined codes such as P303+P361+P353.
    pub code: String,
    /// Published wording; empty when the source supplies only a code.
    pub text: String,
}

/// One published endpoint. Raw category qualifiers/target organs remain
/// authoritative; a category token must never be detached from those limits
/// and reused as an unrestricted classification.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Classification {
    pub endpoint: String,
    pub raw: String,
    pub state: ClassificationState,
    /// Distinct literal category tokens; raw preserves their qualifiers.
    pub categories: Vec<String>,
    /// False for bulk sources that omit label columns. Empty H/P fields must
    /// not be mistaken for a source-confirmed absence of label elements.
    pub label_elements_reported: bool,
    pub hazard_statements: Vec<Statement>,
    pub precautionary_statements: Vec<Statement>,
    /// Source-published GHS01–GHS09 codes; never derived from category severity.
    pub pictograms: Vec<String>,
    /// Several words may be published for differently qualified categories in
    /// one endpoint. Keep them all; do not pick the most severe one silently.
    pub signal_words: Vec<String>,
    pub classified_in: Option<String>,
    pub guidance: Option<String>,
    pub source_locator: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Record {
    pub id: String,
    pub names: Vec<String>,
    /// A published group can have several CAS values; do not choose one.
    pub cas_numbers: Vec<String>,
    pub source_cas_raw: String,
    pub classifications: Vec<Classification>,
}

/// A dated edition of published classifications, not predictions and not an
/// assertion that these classifications are mandatory in every jurisdiction.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Dataset {
    pub schema_version: u32,
    pub id: String,
    pub jurisdiction: String,
    pub edition: String,
    pub available_from: Date,
    /// Exclusive end of declared source-edition coverage.
    pub available_until: Date,
    pub source: Source,
    pub records: Vec<Record>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Evidence {
    pub dataset_id: String,
    pub record: Record,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum LookupState {
    Found,
    NotInSource,
    OutsideSourcePeriod,
    NoSourceForJurisdiction,
}

#[derive(Debug, Clone, Serialize)]
pub struct LookupResult {
    pub jurisdiction: String,
    pub as_of: Date,
    pub state: LookupState,
    /// Evidence records from all eligible sources, not a consensus prediction.
    pub matches: Vec<Evidence>,
    pub conflicting_endpoints: Vec<String>,
    pub sources: BTreeMap<String, Source>,
}
