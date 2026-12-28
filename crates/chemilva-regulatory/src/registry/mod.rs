//! Dated, source-specific catalogs for Japanese and international regimes.
//! V1 化管法 stays available separately through [`crate::Catalog`].

mod codes;
mod model;
mod validate;
use crate::check::{self, Key};
use crate::{Date, Error, Identifier, Status};
pub use model::*;
use std::collections::{HashMap, HashSet};
use std::sync::OnceLock;

type Positions = Vec<(usize, usize)>;

/// All eligible sources are retained. Overlapping source editions are not
/// silently replaced with whichever was inserted last.
pub struct Registry {
    snapshots: Vec<RegistrySnapshot>,
    cas: HashMap<(Law, String), Positions>,
    names: HashMap<(Law, String), Positions>,
    codes: codes::CodeIndex,
}

impl Registry {
    /// Official-source Japanese lists, indexed once. Source editions and
    /// enacted-future projection bounds are explicit in each snapshot.
    pub fn japan() -> Result<&'static Self, Error> {
        static JP: OnceLock<Result<Registry, Error>> = OnceLock::new();
        JP.get_or_init(|| {
            let sources = [
                include_str!("../../data/registry/jp-ishl.json"),
                include_str!("../../data/registry/jp-cscl.json"),
                include_str!("../../data/registry/jp-cscl-previous.json"),
                include_str!("../../data/registry/jp-pdscl-order.json"),
                include_str!("../../data/registry/jp-pdscl-act.json"),
            ];
            let snapshots = sources
                .iter()
                .map(|s| serde_json::from_str(s).map_err(|e| Error(e.to_string())))
                .collect::<Result<Vec<_>, _>>()?;
            Self::new(snapshots)
        })
        .as_ref()
        .map_err(Clone::clone)
    }

    pub fn from_json(json: &str) -> Result<Self, Error> {
        let snapshots = serde_json::from_str(json).map_err(|e| Error(e.to_string()))?;
        Self::new(snapshots)
    }

    pub fn new(snapshots: Vec<RegistrySnapshot>) -> Result<Self, Error> {
        let mut cas: HashMap<(Law, String), Positions> = HashMap::new();
        let mut names: HashMap<(Law, String), Positions> = HashMap::new();
        let mut ids = HashSet::new();
        let mut codes = codes::CodeIndex::new();
        for (si, snapshot) in snapshots.iter().enumerate() {
            validate::snapshot(snapshot)?;
            if !ids.insert(&snapshot.id) {
                return Err(Error("duplicate snapshot id".into()));
            }
            for (ei, entry) in snapshot.entries.iter().enumerate() {
                codes::index(&entry.codes, snapshot.law, (si, ei), &mut codes);
                for value in &entry.cas_numbers {
                    cas.entry((snapshot.law, value.clone()))
                        .or_default()
                        .push((si, ei));
                }
                let names_and_legal = entry.names.iter().chain(std::iter::once(&entry.legal_name));
                for key in check::name_keys(names_and_legal) {
                    names.entry((snapshot.law, key)).or_default().push((si, ei));
                }
            }
        }
        Ok(Self {
            snapshots,
            cas,
            names,
            codes,
        })
    }

    pub fn snapshots(&self) -> &[RegistrySnapshot] {
        &self.snapshots
    }

    pub fn lookup(&self, query: &Identifier, law: Law, date: &Date) -> Result<Screening, Error> {
        let positions = self.positions(query, law)?;
        Ok(self.screen_positions(positions, law, date))
    }

    /// Exact source-specific identifier. Namespace is never inferred from the
    /// identifier's shape; e.g. accession numbers are not CAS numbers.
    pub fn lookup_code(
        &self,
        namespace: &str,
        value: &str,
        law: Law,
        date: &Date,
    ) -> Result<Screening, Error> {
        if !codes::NAMESPACES.contains(&namespace)
            || value.trim().is_empty()
            || value.len() > 4096
            || value.contains('|')
        {
            return Err(Error(
                "unknown/invalid regulatory identifier namespace or value".into(),
            ));
        }
        Ok(self.screen_positions(
            self.codes.get(&(law, namespace.into(), value.into())),
            law,
            date,
        ))
    }

    fn screen_positions(&self, positions: Option<&Positions>, law: Law, date: &Date) -> Screening {
        let mut result = Screening {
            law,
            jurisdiction: law.jurisdiction().into(),
            as_of: date.clone(),
            status: Status::InsufficientInformation,
            reasons: Vec::new(),
            matches: Vec::new(),
            inactive_matches: Vec::new(),
            snapshot_ids: Vec::new(),
            editions: Vec::new(),
            sources: Vec::new(),
        };
        let eligible = self.add_editions(&mut result);
        if eligible.is_empty() {
            result
                .reasons
                .push(if self.snapshots.iter().any(|s| s.law == law) {
                    Reason::OutsideSnapshotPeriod
                } else {
                    Reason::NoSourceForLaw
                });
            return result;
        }
        for &(si, ei) in positions.into_iter().flatten() {
            if !eligible.contains(&si) {
                continue;
            }
            let snapshot = &self.snapshots[si];
            let entry = &snapshot.entries[ei];
            let matched = Match {
                snapshot_id: snapshot.id.clone(),
                entry: entry.clone(),
            };
            if entry.effective.contains(date) {
                result.matches.push(matched);
            } else {
                result.inactive_matches.push(matched);
            }
        }
        summarize(&mut result);
        result
    }

    /// Record every edition that applies on the queried date and return their
    /// positions.
    fn add_editions(&self, result: &mut Screening) -> HashSet<usize> {
        let mut eligible = HashSet::new();
        for (i, s) in self.snapshots.iter().enumerate() {
            if s.law != result.law || !s.coverage.contains(&result.as_of) {
                continue;
            }
            eligible.insert(i);
            // Still answered, from an edition that no later one has replaced,
            // but the answer says it was not verified for this date.
            if !s.covers(&result.as_of) && !result.reasons.contains(&Reason::OutsideSnapshotPeriod)
            {
                result.reasons.push(Reason::OutsideSnapshotPeriod);
            }
            result.snapshot_ids.push(s.id.clone());
            result.editions.push(Edition {
                snapshot_id: s.id.clone(),
                coverage: s.coverage.clone(),
                basis: s.coverage_basis,
            });
            result.sources.push(s.source.clone());
        }
        eligible
    }

    fn positions(&self, query: &Identifier, law: Law) -> Result<Option<&Positions>, Error> {
        Ok(match check::key(query, "empty name")? {
            Key::Cas(cas) => self.cas.get(&(law, cas.to_string())),
            Key::Name(name) => self.names.get(&(law, name)),
        })
    }
}

fn summarize(r: &mut Screening) {
    if r.matches.is_empty() {
        r.reasons.push(if r.inactive_matches.is_empty() {
            Reason::NotInSourceList
        } else {
            Reason::NotEffectiveOnDate
        });
        return;
    }
    r.status = Status::NeedsReview;
    r.reasons
        .extend([Reason::SourceListMatch, Reason::ConditionsNotEvaluated]);
    if r.matches.len() > 1 {
        r.reasons.push(Reason::MultipleCandidates);
    }
    let mut by_id: HashMap<&str, &Entry> = HashMap::new();
    for m in &r.matches {
        if by_id
            .insert(&m.entry.id, &m.entry)
            .is_some_and(|previous| previous != &m.entry)
        {
            r.reasons.push(Reason::ConflictingSources);
            break;
        }
    }
}
