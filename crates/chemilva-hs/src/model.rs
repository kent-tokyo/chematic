use crate::{Code, Level};
use chemilva_core::{Date, Source};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Direction {
    Import,
    Export,
}

/// One line of a tariff table.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Node {
    pub code: Code,
    /// Published description. It often reads only with `groups` and the
    /// descriptions of the parent codes, for example "その他のもの".
    pub name: String,
    /// Uncoded group captions between the parent code and this line.
    pub groups: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name_en: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub groups_en: Vec<String>,
}

/// A dated tariff table for one jurisdiction and trade direction.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Dataset {
    pub schema_version: u32,
    pub id: String,
    pub jurisdiction: String,
    pub direction: Direction,
    pub hs_edition: String,
    pub effective_from: Date,
    /// Exclusive.
    pub effective_until: Date,
    /// Last day the table was compared with the publisher's pages.
    pub verified_on: Date,
    pub sources: Vec<Source>,
    pub nodes: Vec<Node>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Entry {
    pub level: Level,
    #[serde(flatten)]
    pub node: Node,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum State {
    Found,
    NotFound,
    /// The chapter is not in this table. This says nothing about the goods.
    OutOfScope,
    /// The basis date is outside the table's period.
    OutsideSourcePeriod,
}

/// Which table answered, so that a result can be reproduced and checked.
#[derive(Debug, Clone, Serialize)]
pub struct Basis {
    pub table_id: String,
    pub jurisdiction: String,
    pub direction: Direction,
    pub hs_edition: String,
    pub as_of: Date,
    pub verified_on: Date,
    /// True when `as_of` is later than `verified_on`: the publisher may have
    /// revised the table since.
    pub newer_than_verification: bool,
    pub sources: Vec<Source>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Lookup {
    pub state: State,
    pub code: Code,
    pub entry: Option<Entry>,
    /// Chapter first.
    pub ancestors: Vec<Entry>,
    /// Direct children.
    pub children: Vec<Entry>,
    pub basis: Basis,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MatchKind {
    Exact,
    Prefix,
    Contains,
}

/// A description match. It is a place to start reading, not a classification.
#[derive(Debug, Clone, Serialize)]
pub struct Match {
    pub kind: MatchKind,
    #[serde(flatten)]
    pub entry: Entry,
    /// Chapter first.
    pub ancestors: Vec<Entry>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Search {
    pub state: State,
    pub query: String,
    /// Number of matching lines before `limit` was applied.
    pub total: usize,
    pub matches: Vec<Match>,
    pub basis: Basis,
}
