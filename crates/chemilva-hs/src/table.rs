use crate::{Basis, Code, Dataset, Direction, Entry, Lookup, Match, Node, Search, State, text};
use chemilva_core::{Date, Error};
use std::collections::BTreeMap;

const JP_IMPORT: &str = include_str!("../data/jp-import.json");
const JP_EXPORT: &str = include_str!("../data/jp-export.json");

/// A validated tariff table, indexed by code.
#[derive(Debug, Clone)]
pub struct Table {
    dataset: Dataset,
    index: BTreeMap<Code, usize>,
}

impl Table {
    /// The bundled Japan Customs table for imports or exports.
    pub fn japan(direction: Direction) -> Result<Self, Error> {
        Self::from_json(match direction {
            Direction::Import => JP_IMPORT,
            Direction::Export => JP_EXPORT,
        })
    }

    pub fn from_json(json: &str) -> Result<Self, Error> {
        Self::new(serde_json::from_str(json).map_err(|e| Error(e.to_string()))?)
    }

    pub fn new(dataset: Dataset) -> Result<Self, Error> {
        let d = &dataset;
        if d.schema_version != 1
            || d.id.is_empty()
            || d.jurisdiction.is_empty()
            || d.hs_edition.is_empty()
            || d.effective_from >= d.effective_until
            || d.nodes.is_empty()
        {
            return Err(Error("invalid tariff dataset metadata".into()));
        }
        if d.sources.is_empty()
            || d.sources.iter().any(|s| {
                s.sha256.len() != 64
                    || !s.sha256.bytes().all(|b| b.is_ascii_hexdigit())
                    || !s.url.starts_with("https://")
                    || !s.terms_url.starts_with("https://")
                    || s.attribution.trim().is_empty()
            })
        {
            return Err(Error("invalid tariff source provenance".into()));
        }
        let mut index = BTreeMap::new();
        for (i, node) in d.nodes.iter().enumerate() {
            if node.name.trim().is_empty() {
                return Err(Error(format!("empty description: {}", node.code)));
            }
            if index.insert(node.code.clone(), i).is_some() {
                return Err(Error(format!("duplicate code: {}", node.code)));
            }
        }
        for code in index.keys() {
            if code.parent().is_some_and(|p| !index.contains_key(&p)) {
                return Err(Error(format!("code without its parent: {code}")));
            }
        }
        Ok(Self { dataset, index })
    }

    pub fn dataset(&self) -> &Dataset {
        &self.dataset
    }

    pub(crate) fn basis(&self, as_of: &Date) -> Basis {
        let d = &self.dataset;
        Basis {
            table_id: d.id.clone(),
            jurisdiction: d.jurisdiction.clone(),
            direction: d.direction,
            hs_edition: d.hs_edition.clone(),
            as_of: as_of.clone(),
            verified_on: d.verified_on.clone(),
            newer_than_verification: as_of > &d.verified_on,
            sources: d.sources.clone(),
        }
    }

    pub(crate) fn covers(&self, day: &Date) -> bool {
        day >= &self.dataset.effective_from && day < &self.dataset.effective_until
    }

    fn entry(node: &Node) -> Entry {
        Entry {
            level: node.code.level(),
            node: node.clone(),
        }
    }

    fn ancestors(&self, code: &Code) -> Vec<Entry> {
        let mut result = Vec::new();
        let mut next = code.parent();
        while let Some(code) = next {
            if let Some(&i) = self.index.get(&code) {
                result.push(Self::entry(&self.dataset.nodes[i]));
            }
            next = code.parent();
        }
        result.reverse();
        result
    }

    /// Look up one code. A chapter the table does not hold is `OutOfScope`.
    pub fn lookup(&self, code: &Code, as_of: &Date) -> Lookup {
        let mut result = Lookup {
            state: State::OutsideSourcePeriod,
            code: code.clone(),
            entry: None,
            ancestors: Vec::new(),
            children: Vec::new(),
            basis: self.basis(as_of),
        };
        if !self.covers(as_of) {
            return result;
        }
        if let Some(&i) = self.index.get(code) {
            result.state = State::Found;
            result.entry = Some(Self::entry(&self.dataset.nodes[i]));
            result.ancestors = self.ancestors(code);
            result.children = self
                .dataset
                .nodes
                .iter()
                .filter(|n| n.code.parent().as_ref() == Some(code))
                .map(Self::entry)
                .collect();
        } else {
            let chapter_held = self.index.keys().any(|c| c.chapter() == code.chapter());
            result.state = if chapter_held {
                State::NotFound
            } else {
                State::OutOfScope
            };
        }
        result
    }

    /// Find lines whose own Japanese or English description matches. Parent
    /// descriptions are returned with each match but are not searched.
    pub fn search(&self, query: &str, as_of: &Date, limit: usize) -> Result<Search, Error> {
        let folded = text::fold(query);
        if folded.is_empty() {
            return Err(Error("empty search text".into()));
        }
        let mut result = Search {
            state: State::OutsideSourcePeriod,
            query: query.into(),
            total: 0,
            matches: Vec::new(),
            basis: self.basis(as_of),
        };
        if !self.covers(as_of) {
            return Ok(result);
        }
        let mut hits: Vec<_> = self
            .dataset
            .nodes
            .iter()
            .filter_map(|node| {
                let ja = text::rank(&folded, &node.name);
                let en = node.name_en.as_deref().and_then(|n| text::rank(&folded, n));
                let kind = ja.into_iter().chain(en).min()?;
                Some((kind, node))
            })
            .collect();
        // Better match first, then the more general code.
        hits.sort_by_key(|(kind, n)| (*kind, n.code.as_str().len(), n.code.clone()));
        result.total = hits.len();
        result.state = if hits.is_empty() {
            State::NotFound
        } else {
            State::Found
        };
        result.matches = hits
            .into_iter()
            .take(limit)
            .map(|(kind, node)| Match {
                kind,
                entry: Self::entry(node),
                ancestors: self.ancestors(&node.code),
            })
            .collect();
        Ok(result)
    }
}
