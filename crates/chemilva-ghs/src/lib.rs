//! Published GHS classification lookup and normalization. No predictions,
//! automatic hazard generation, or network access are part of this crate.
#![forbid(unsafe_code)]

mod model;
mod normalize;
mod validate;
use chematic_resolver::{is_valid_cas, normalize_name};
pub use chemilva_core::{Date, Error, Identifier, Source};
pub use model::*;
pub use normalize::normalize;
use std::collections::{BTreeMap, HashMap, HashSet};

type Positions = Vec<(usize, usize)>;

/// Reusable index over published source editions. All candidates and conflicts
/// survive. A missing or unclassifiable endpoint is never treated as safe.
#[derive(Default)]
pub struct Catalog {
    datasets: Vec<Dataset>,
    cas: HashMap<String, Positions>,
    names: HashMap<String, Positions>,
}

impl Catalog {
    pub fn from_json(json: &str) -> Result<Self, Error> {
        Self::new(serde_json::from_str(json).map_err(|e| Error(e.to_string()))?)
    }

    pub fn new(datasets: Vec<Dataset>) -> Result<Self, Error> {
        let mut cas: HashMap<String, Positions> = HashMap::new();
        let mut names: HashMap<String, Positions> = HashMap::new();
        let mut ids = HashSet::new();
        for (di, d) in datasets.iter().enumerate() {
            validate::dataset(d)?;
            if !ids.insert(&d.id) {
                return Err(Error("duplicate GHS dataset id".into()));
            }
            for (ri, record) in d.records.iter().enumerate() {
                let mut keys = record.cas_numbers.clone();
                keys.sort();
                keys.dedup();
                for key in keys {
                    cas.entry(key).or_default().push((di, ri));
                }
                let mut keys: Vec<_> = record.names.iter().map(|s| normalize_name(s)).collect();
                keys.sort();
                keys.dedup();
                for key in keys {
                    names.entry(key).or_default().push((di, ri));
                }
            }
        }
        Ok(Self {
            datasets,
            cas,
            names,
        })
    }

    pub fn datasets(&self) -> &[Dataset] {
        &self.datasets
    }

    pub fn lookup(
        &self,
        query: &Identifier,
        jurisdiction: &str,
        day: &Date,
    ) -> Result<LookupResult, Error> {
        let positions = self.positions(query)?;
        let selected = self.editions(jurisdiction, day);
        let mut result = LookupResult {
            jurisdiction: jurisdiction.into(),
            as_of: day.clone(),
            state: LookupState::NotInSource,
            matches: Vec::new(),
            conflicting_endpoints: Vec::new(),
            sources: BTreeMap::new(),
        };
        for (i, d) in self.datasets.iter().enumerate() {
            if selected.contains(&i) {
                result.sources.insert(d.id.clone(), d.source.clone());
            }
        }
        if selected.is_empty() {
            result.state = if self.datasets.iter().any(|d| d.jurisdiction == jurisdiction) {
                LookupState::OutsideSourcePeriod
            } else {
                LookupState::NoSourceForJurisdiction
            };
            return Ok(result);
        }
        for &(di, ri) in positions
            .into_iter()
            .flatten()
            .filter(|(di, _)| selected.contains(di))
        {
            result.matches.push(Evidence {
                dataset_id: self.datasets[di].id.clone(),
                record: self.datasets[di].records[ri].clone(),
            });
        }
        if !result.matches.is_empty() {
            result.state = LookupState::Found;
        }
        result.conflicting_endpoints = conflicts(&result.matches);
        Ok(result)
    }

    fn positions(&self, query: &Identifier) -> Result<Option<&Positions>, Error> {
        match query {
            Identifier::Cas(s) if is_valid_cas(s) => Ok(self.cas.get(s)),
            Identifier::Cas(_) => Err(Error("invalid CAS registry number".into())),
            Identifier::Name(s) => {
                let key = normalize_name(s);
                if key.is_empty() {
                    Err(Error("empty substance name".into()))
                } else {
                    Ok(self.names.get(&key))
                }
            }
        }
    }

    /// Datasets of this jurisdiction that were available on `day`.
    fn editions(&self, jurisdiction: &str, day: &Date) -> HashSet<usize> {
        self.datasets
            .iter()
            .enumerate()
            .filter(|(_, d)| {
                d.jurisdiction == jurisdiction
                    && day >= &d.available_from
                    && day < &d.available_until
                    && day <= &d.source.retrieved_on
            })
            .map(|(i, _)| i)
            .collect()
    }
}

fn conflicts(evidence: &[Evidence]) -> Vec<String> {
    let mut seen = HashMap::new();
    let mut result = Vec::new();
    for m in evidence {
        for c in &m.record.classifications {
            let value = c.raw.split_whitespace().collect::<String>();
            if seen
                .insert(&c.endpoint, value.clone())
                .is_some_and(|old| old != value)
                && !result.contains(&c.endpoint)
            {
                result.push(c.endpoint.clone());
            }
        }
    }
    result.sort();
    result
}

/// Check a supplied published record without acquiring or embedding a dataset.
pub fn validate_record(record: &Record) -> Result<(), Error> {
    validate::record(record)
}
