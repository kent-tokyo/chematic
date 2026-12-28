//! Which documents may be affected by a revised list.
use crate::{Error, StructuredDocument};
use chematic_regulatory::registry::{Entry, Law, Registry, RegistrySnapshot};
use chematic_resolver::normalize_name;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum RuleChangeKind {
    Added,
    Removed,
    Modified,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct RuleChange {
    pub law: Law,
    pub entry_id: String,
    pub kind: RuleChangeKind,
    pub legal_name: String,
    pub cas_numbers: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Affected {
    pub document_id: String,
    pub component_id: String,
    /// Index into [`RuleChanges::changes`].
    pub change: usize,
}

/// The difference of two list editions, indexed for many documents.
#[derive(Debug, Clone, Serialize)]
#[non_exhaustive]
pub struct RuleChanges {
    pub changes: Vec<RuleChange>,
    /// Changes without a CAS number (groups), which need a manual look.
    pub manual: Vec<usize>,
    #[serde(skip)]
    cas: HashMap<String, Vec<usize>>,
    #[serde(skip)]
    names: HashMap<String, Vec<usize>>,
}

#[derive(Default)]
struct Rows<'a> {
    content: BTreeSet<String>,
    entries: Vec<&'a Entry>,
}

/// Fields that change what an entry means; workbook positions do not.
fn content(e: &Entry) -> String {
    let codes: BTreeMap<_, _> = e
        .codes
        .iter()
        .filter(|(k, _)| !k.starts_with("source_") && k.as_str() != "effective_date_basis")
        .collect();
    let mut names = e.names.clone();
    names.sort();
    let mut cas = e.cas_numbers.clone();
    cas.sort();
    format!(
        "{names:?}{cas:?}{:?}{:?}{codes:?}{:?}{:?}{:?}",
        e.legal_name, e.designation, e.notes, e.scope, e.effective
    )
}

fn index(snapshots: &[RegistrySnapshot]) -> BTreeMap<(String, String), (Law, Rows<'_>)> {
    let mut out = BTreeMap::new();
    for s in snapshots {
        for e in &s.entries {
            let key = (format!("{:?}", s.law), e.id.clone());
            let (_, rows) = out.entry(key).or_insert_with(|| (s.law, Rows::default()));
            rows.content.insert(content(e));
            rows.entries.push(e);
        }
    }
    out
}

impl RuleChanges {
    /// [`RuleChanges::between`] for two validated snapshot arrays in JSON.
    pub fn from_json(previous: &str, current: &str) -> Result<Self, Error> {
        let previous = Registry::from_json(previous)?;
        let current = Registry::from_json(current)?;
        Ok(Self::between(previous.snapshots(), current.snapshots()))
    }

    /// Compare entries by law and entry id.
    pub fn between(previous: &[RegistrySnapshot], current: &[RegistrySnapshot]) -> Self {
        let (old, new) = (index(previous), index(current));
        let keys: BTreeSet<_> = old.keys().chain(new.keys()).collect();
        let mut out = Self {
            changes: Vec::new(),
            manual: Vec::new(),
            cas: HashMap::new(),
            names: HashMap::new(),
        };
        for key in keys {
            let (a, b) = (old.get(key), new.get(key));
            let kind = match (a, b) {
                (Some(a), Some(b)) if a.1.content == b.1.content => continue,
                (Some(_), Some(_)) => RuleChangeKind::Modified,
                (Some(_), None) => RuleChangeKind::Removed,
                _ => RuleChangeKind::Added,
            };
            let rows: Vec<_> = a.iter().chain(&b).collect();
            let Some(&&(law, _)) = rows.first() else {
                continue;
            };
            let entries = rows.iter().flat_map(|(_, r)| &r.entries);
            out.push(*law, &key.1, kind, entries);
        }
        out
    }

    fn push<'a>(
        &mut self,
        law: Law,
        entry_id: &str,
        kind: RuleChangeKind,
        entries: impl Iterator<Item = &'a &'a Entry>,
    ) {
        let index = self.changes.len();
        let (mut cas, mut names, mut legal_name) = (BTreeSet::new(), BTreeSet::new(), "");
        for e in entries {
            cas.extend(e.cas_numbers.iter().cloned());
            names.extend(e.names.iter().map(|n| normalize_name(n)));
            names.insert(normalize_name(&e.legal_name));
            legal_name = &e.legal_name;
        }
        for c in &cas {
            self.cas.entry(c.clone()).or_default().push(index);
        }
        for n in names {
            self.names.entry(n).or_default().push(index);
        }
        if cas.is_empty() {
            self.manual.push(index);
        }
        self.changes.push(RuleChange {
            law,
            entry_id: entry_id.into(),
            kind,
            legal_name: legal_name.into(),
            cas_numbers: cas.into_iter().collect(),
        });
    }

    /// Components of one document that a change may concern, by CAS or name.
    pub fn affects(&self, document: &StructuredDocument) -> Vec<Affected> {
        let mut out = Vec::new();
        for c in &document.document.composition.components {
            let by_cas = c.cas.as_ref().and_then(|c| self.cas.get(c));
            let by_name = self.names.get(&normalize_name(&c.name));
            let found: BTreeSet<_> = by_cas.into_iter().chain(by_name).flatten().collect();
            out.extend(found.into_iter().map(|&change| Affected {
                document_id: document.document.id.clone(),
                component_id: c.id.clone(),
                change,
            }));
        }
        out
    }
}
