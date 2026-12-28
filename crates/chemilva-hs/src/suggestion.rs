use crate::{Basis, Code, Level};
use serde::Serialize;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    /// One candidate meets the conditions checked. Not a ruling.
    SingleCandidate,
    MultipleCandidates,
    NeedsInformation,
    ConflictingEvidence,
    OutOfScope,
    Unknown,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceKind {
    /// The CAS number is in the bundled substance list.
    CasNumber,
    /// The name is in the bundled substance list.
    SubstanceName,
    /// The name equals a tariff line's description.
    TariffDescription,
    /// Functional groups read from the SMILES.
    Structure,
    ChapterNote,
}

#[derive(Debug, Clone, Serialize)]
pub struct Evidence {
    pub kind: EvidenceKind,
    pub detail: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct National {
    pub code: Code,
    pub name: String,
    pub groups: Vec<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Candidate {
    pub code: Code,
    pub level: Level,
    pub name: String,
    pub name_en: Option<String>,
    /// Japanese nine-digit lines under this code. With more than one, the
    /// description of each has to be checked.
    pub national: Vec<National>,
    pub evidence: Vec<Evidence>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Suggestion {
    pub status: Status,
    pub candidates: Vec<Candidate>,
    /// Field names of [`Product`](crate::Product) that would be needed.
    pub missing_information: Vec<String>,
    /// Why there is no candidate, or what still has to be checked.
    pub notes: Vec<Evidence>,
    /// Always true: only customs can rule on a classification.
    pub requires_review: bool,
    pub basis: Basis,
}
