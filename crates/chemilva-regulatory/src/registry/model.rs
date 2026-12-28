use crate::{Date, Source, Status};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// A source regime, not a claim that all obligations under that law are modelled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Law {
    JpPrtr,
    JpIshl,
    JpPdscl,
    JpCscl,
    EuReach,
    EuClp,
    UsTsca,
    CnIecsc,
    KrKreach,
}

impl Law {
    pub fn jurisdiction(self) -> &'static str {
        match self {
            Self::JpPrtr | Self::JpIshl | Self::JpPdscl | Self::JpCscl => "JP",
            Self::EuReach | Self::EuClp => "EU",
            Self::UsTsca => "US",
            Self::CnIecsc => "CN",
            Self::KrKreach => "KR",
        }
    }
}

/// Effective interval: inclusive start, exclusive end. A publication date and
/// an effective date are separate facts; future and withdrawn entries survive.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub from: Date,
    pub until: Option<Date>,
}

impl Period {
    pub fn contains(&self, date: &Date) -> bool {
        date >= &self.from && self.until.as_ref().is_none_or(|end| date < end)
    }
}

/// Legal scope retained independently of the identifiers used for searching.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Scope {
    NamedSubstance,
    Group,
    Conditional,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CoverageBasis {
    VerifiedEdition,
    /// Projection of already enacted amendments, never a currency guarantee.
    EnactedProjection,
}

/// Source-specific fields are preserved as strings, never coerced into the
/// Japanese PRTR categories. Inventory status is not an application decision.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Entry {
    pub id: String,
    pub names: Vec<String>,
    pub cas_numbers: Vec<String>,
    pub legal_name: String,
    pub designation: String,
    pub codes: BTreeMap<String, String>,
    pub notes: String,
    pub scope: Scope,
    pub effective: Period,
    pub announced_on: Option<Date>,
    /// Original row, article, paragraph, or other stable source locator.
    pub source_locator: String,
}

/// Version 2 supports several regimes without changing the v1 PRTR JSON.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RegistrySnapshot {
    pub schema_version: u32,
    pub id: String,
    pub law: Law,
    /// Exact source-edition period asserted by the maintainer. Runtime lookup
    /// never extrapolates this period from the machine clock or retrieval date.
    pub coverage: Period,
    pub coverage_basis: CoverageBasis,
    pub source: Source,
    pub entries: Vec<Entry>,
}

impl RegistrySnapshot {
    pub fn covers(&self, date: &Date) -> bool {
        self.coverage.contains(date)
            && (self.coverage_basis == CoverageBasis::EnactedProjection
                || date <= &self.source.retrieved_on)
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct Edition {
    pub snapshot_id: String,
    pub coverage: Period,
    pub basis: CoverageBasis,
}

#[derive(Debug, Clone, Serialize)]
pub struct Match {
    pub snapshot_id: String,
    pub entry: Entry,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Reason {
    SourceListMatch,
    ConditionsNotEvaluated,
    NotInSourceList,
    OutsideSnapshotPeriod,
    NoSourceForLaw,
    NotEffectiveOnDate,
    MultipleCandidates,
    ConflictingSources,
}

#[derive(Debug, Clone, Serialize)]
pub struct Screening {
    pub law: Law,
    pub jurisdiction: String,
    pub as_of: Date,
    pub status: Status,
    pub reasons: Vec<Reason>,
    pub matches: Vec<Match>,
    pub inactive_matches: Vec<Match>,
    pub snapshot_ids: Vec<String>,
    pub editions: Vec<Edition>,
    pub sources: Vec<Source>,
}
