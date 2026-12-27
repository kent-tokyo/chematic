//! Offline regulatory **list screening**, not a legal-compliance decision.
//!
//! The bundled NITE list maps confirmed CAS numbers and Japanese names to
//! Japan's Chemical Release and Transfer Register / SDS designations. No
//! network access, hazard prediction, salt stripping or fuzzy matching occurs.
//!
//! ```
//! use chematic_regulatory::{Catalog, Identifier, Status};
//! let result = Catalog::japan().unwrap().lookup(
//!     &Identifier::Cas("71-43-2".into()), "JP", &"2026-12-27".parse().unwrap()
//! ).unwrap();
//! assert_eq!(result.matches[0].cas.as_deref(), Some("71-43-2"));
//! assert_eq!(result.status, Status::NeedsReview);
//! ```
#![forbid(unsafe_code)]

mod date;
pub mod mixture;
mod model;
pub mod registry;
mod validate;
use chematic_resolver::{is_valid_cas, normalize_name};
pub use date::Date;
pub use model::*;
use std::{collections::HashMap, fmt, sync::OnceLock};

/// Invalid input or snapshot. An absent source-list hit is a normal result.
#[derive(Debug, Clone)]
pub struct Error(pub String);
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for Error {}

/// Validated, indexed snapshot, reusable across an entire substance master.
pub struct Catalog {
    snapshot: Snapshot,
    cas: HashMap<String, Vec<usize>>,
    names: HashMap<String, Vec<usize>>,
}

impl Catalog {
    /// Load a locally supplied snapshot in the same versioned JSON schema.
    pub fn from_json(json: &str) -> Result<Self, Error> {
        let snapshot: Snapshot = serde_json::from_str(json).map_err(|e| Error(e.to_string()))?;
        validate::validate(&snapshot)?;
        let mut cas: HashMap<String, Vec<usize>> = HashMap::new();
        let mut names: HashMap<String, Vec<usize>> = HashMap::new();
        for (i, row) in snapshot.substances.iter().enumerate() {
            if let Some(c) = &row.cas {
                cas.entry(c.clone()).or_default().push(i);
            }
            let mut keys = vec![normalize_name(&row.name)];
            keys.extend(
                row.designations
                    .iter()
                    .map(|d| normalize_name(&d.legal_name)),
            );
            keys.sort();
            keys.dedup();
            for key in keys {
                names.entry(key).or_default().push(i);
            }
        }
        Ok(Self {
            snapshot,
            cas,
            names,
        })
    }

    /// Bundled edition, parsed and indexed once per process. Failure is returned
    /// instead of panicking, including if a future bundled data edit is invalid.
    pub fn japan() -> Result<&'static Self, Error> {
        static JP: OnceLock<Result<Catalog, Error>> = OnceLock::new();
        JP.get_or_init(|| Self::from_json(include_str!("../data/jp-kakanho.json")))
            .as_ref()
            .map_err(Clone::clone)
    }

    pub fn snapshot(&self) -> &Snapshot {
        &self.snapshot
    }

    /// Names are normalized exactly as in the resolver (width, hyphens and spaces).
    /// No spelling, salt, hydrate or isomer inference is performed. Every
    /// candidate is returned; a legal group name may match many substances.
    pub fn lookup(
        &self,
        query: &Identifier,
        jurisdiction: &str,
        as_of: &Date,
    ) -> Result<LookupResult, Error> {
        let indices = match query {
            Identifier::Cas(s) => {
                if !is_valid_cas(s) {
                    return Err(Error("invalid CAS registry number".into()));
                }
                self.cas.get(s)
            }
            Identifier::Name(s) => {
                let key = normalize_name(s);
                if key.is_empty() {
                    return Err(Error("empty substance name".into()));
                }
                self.names.get(&key)
            }
        };
        let s = &self.snapshot;
        let mut result = LookupResult {
            query: query.clone(),
            jurisdiction: jurisdiction.into(),
            as_of: as_of.clone(),
            snapshot_id: s.id.clone(),
            effective_from: s.effective_from.clone(),
            covered_through: s.covered_through.clone(),
            status: Status::InsufficientInformation,
            reasons: Vec::new(),
            matches: Vec::new(),
            sources: vec![s.source.clone()],
        };
        if jurisdiction != s.jurisdiction {
            result.reasons.push(Reason::UnsupportedJurisdiction);
        } else if as_of < &s.effective_from {
            result.reasons.push(Reason::OutsideSnapshotPeriod);
        } else {
            // A date after the last verification is still answered from this
            // edition, and says so.
            if as_of > &s.covered_through {
                result.reasons.push(Reason::OutsideSnapshotPeriod);
            }
            if let Some(indices) = indices {
                result.status = Status::NeedsReview;
                result.matches = indices.iter().map(|&i| s.substances[i].clone()).collect();
                result
                    .reasons
                    .extend([Reason::SourceListMatch, Reason::ConditionsNotEvaluated]);
                if matches!(query, Identifier::Name(_)) && indices.len() > 1 {
                    result.reasons.push(Reason::AmbiguousName);
                }
            } else {
                result.reasons.push(Reason::NotInSourceList);
            }
        }
        Ok(result)
    }

    /// Preserve input order and per-record errors; build the catalog only once.
    pub fn lookup_many(
        &self,
        queries: &[Identifier],
        jurisdiction: &str,
        as_of: &Date,
    ) -> Vec<Result<LookupResult, Error>> {
        queries
            .iter()
            .map(|q| self.lookup(q, jurisdiction, as_of))
            .collect()
    }
}
