//! Offline regulatory **list screening**, not a legal-compliance decision.
//!
//! The bundled NITE list maps confirmed CAS numbers and Japanese names to
//! Japan's Chemical Release and Transfer Register / SDS designations. No
//! network access, hazard prediction, salt stripping or fuzzy matching occurs.
//!
//! ```
//! use chemilva_regulatory::{Catalog, Identifier, Status};
//! let result = Catalog::japan().unwrap().lookup(
//!     &Identifier::Cas("71-43-2".into()), "JP", &"2026-12-27".parse().unwrap()
//! ).unwrap();
//! assert_eq!(result.matches[0].cas.as_deref(), Some("71-43-2"));
//! assert_eq!(result.status, Status::NeedsReview);
//! ```
#![forbid(unsafe_code)]

mod check;
pub mod mixture;
mod model;
pub mod registry;
mod validate;
use check::Key;
pub use chemilva_core::{Date, Error, Identifier, Source};
pub use model::*;
use std::{collections::HashMap, sync::OnceLock};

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
            let legal_names = row.designations.iter().map(|d| &d.legal_name);
            for key in check::name_keys(std::iter::once(&row.name).chain(legal_names)) {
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
        let indices = match check::key(query, "empty substance name")? {
            Key::Cas(cas) => self.cas.get(cas),
            Key::Name(name) => self.names.get(&name),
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
