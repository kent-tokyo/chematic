//! CTfile query atoms that [`chematic_core::Molecule`] has no model for,
//! carried as atom properties so that an annotated read, edit and write keeps
//! them:
//!
//! - atom lists (V2000 `L` atoms with `M  ALS` or the old atom-list block,
//!   V3000 `[C,N,O]` / `"NOT [C,N,O]"`) become wildcard atoms with the
//!   [`ATOM_LIST_PROPERTY`] in V3000 spelling (`[C,N,O]` or `NOT [C,N,O]`);
//! - V2000 `M  SUB`, `M  RBC` and `M  UNS` become the V3000 attributes
//!   `SUBST=`, `RBCNT=` and `UNSAT=` in the `ctfile:v3000` atom property.
//!
//! The readers RDKit 2026.09.3 follows read the same lists and constraints.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use chematic_core::annotated::AnnotatedMolecule;
use chematic_core::{AtomIdx, Element};

use super::{Omission, V3000_ATTRIBUTES_PROPERTY, note};

/// Atom property holding a CTfile atom list in V3000 spelling: `[C,N,O]`, or
/// `NOT [C,N,O]` for an exclusion list. The atom itself is a wildcard.
pub const ATOM_LIST_PROPERTY: &str = "ctfile:atom_list";

/// V2000 query property lines and their V3000 attribute keys.
const V2000_QUERY_LINES: [(&str, &str); 3] = [
    ("M  SUB", "SUBST"),
    ("M  RBC", "RBCNT"),
    ("M  UNS", "UNSAT"),
];

/// An input with its atom-list symbols replaced by `*`, plus what was taken
/// out, by 0-based atom position.
pub(super) struct Prepared {
    pub text: String,
    lists: BTreeMap<usize, String>,
    attributes: BTreeMap<usize, Vec<String>>,
}

impl Prepared {
    /// Put the lists and query attributes onto `doc`'s atoms.
    pub fn attach(self, doc: &mut AnnotatedMolecule) {
        let n = doc.molecule().atom_count();
        for (atom, list) in self.lists {
            if atom < n {
                doc.set_atom_property(AtomIdx(atom as u32), ATOM_LIST_PROPERTY, list);
            }
        }
        for (atom, tokens) in self.attributes {
            if atom >= n {
                continue;
            }
            let idx = AtomIdx(atom as u32);
            let mut value = doc
                .atom_property(idx, V3000_ATTRIBUTES_PROPERTY)
                .unwrap_or("")
                .to_owned();
            for token in tokens {
                if !value.is_empty() {
                    value.push(' ');
                }
                value.push_str(&token);
            }
            doc.set_atom_property(idx, V3000_ATTRIBUTES_PROPERTY, value);
        }
    }
}

/// Take the atom lists and `M  SUB`/`RBC`/`UNS` lines out of a V2000 block.
/// An `L` atom without a list is left alone (the reader refuses it).
pub(super) fn prepare_v2000(input: &str) -> Prepared {
    let lines: Vec<&str> = input.lines().collect();
    let count = |range: std::ops::Range<usize>| {
        lines
            .get(3)
            .and_then(|l| l.get(range))
            .and_then(|f| f.trim().parse::<usize>().ok())
            .unwrap_or(0)
    };
    let (atoms, bonds) = (count(0..3), count(3..6));
    let mut lists = BTreeMap::new();
    let mut old_lists = BTreeMap::new();
    let mut attributes: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    for line in lines.iter().skip(4 + atoms + bonds) {
        let line = line.trim_end_matches('\r');
        if line.starts_with("M  END") {
            break;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();
        if line.starts_with("M  ALS") {
            // M  ALS aaa nn e sss sss ...
            if let (Some(atom), Some(exclude)) = (atom_number(tokens.get(2)), tokens.get(4)) {
                let symbols: Vec<&str> = tokens.get(5..).unwrap_or(&[]).to_vec();
                lists.insert(atom, list_text(*exclude == "T", &symbols));
            }
        } else if let Some((_, key)) = V2000_QUERY_LINES.iter().find(|(p, _)| line.starts_with(p)) {
            for pair in tokens.get(3..).unwrap_or(&[]).chunks(2) {
                if let [atom, value] = pair
                    && let Some(atom) = atom_number(Some(atom))
                {
                    attributes
                        .entry(atom)
                        .or_default()
                        .push(format!("{key}={value}"));
                }
            }
        } else if !line.starts_with("M  ")
            && let [atom, exclude, n, numbers @ ..] = tokens.as_slice()
            && matches!(*exclude, "T" | "F")
            && let (Some(atom), Ok(n)) = (atom_number(Some(atom)), n.parse::<usize>())
            && n == numbers.len()
        {
            // Old atom-list block: `aaa kSSSSn 111 222 ...` (atomic numbers).
            let symbols: Option<Vec<&str>> = numbers
                .iter()
                .map(|z| {
                    z.parse::<u8>()
                        .ok()
                        .and_then(Element::from_atomic_number)
                        .map(Element::symbol)
                })
                .collect();
            if let Some(symbols) = symbols {
                old_lists.insert(atom, list_text(*exclude == "T", &symbols));
            }
        }
    }
    for (atom, list) in old_lists {
        lists.entry(atom).or_insert(list);
    }
    let mut out = String::with_capacity(input.len());
    for (i, line) in input.split_inclusive('\n').enumerate() {
        let atom = i.wrapping_sub(4);
        if i >= 4
            && atom < atoms
            && lists.contains_key(&atom)
            && line.get(31..34).is_some_and(|s| s.trim() == "L")
        {
            out.push_str(&line[..31]);
            out.push_str("*  ");
            out.push_str(&line[34..]);
        } else {
            out.push_str(line);
        }
    }
    lists.retain(|&atom, _| {
        lines
            .get(4 + atom)
            .and_then(|l| l.get(31..34))
            .is_some_and(|s| s.trim() == "L")
    });
    Prepared {
        text: out,
        lists,
        attributes,
    }
}

/// Take the atom lists out of a V3000 block's ATOM records.
pub(super) fn prepare_v3000(input: &str) -> Prepared {
    let mut lists = BTreeMap::new();
    let mut out = String::with_capacity(input.len());
    let (mut in_atoms, mut position, mut continued) = (false, 0usize, false);
    for line in input.split_inclusive('\n') {
        let body = line.trim_end_matches(['\n', '\r']);
        let payload = body.strip_prefix("M  V30 ").unwrap_or("");
        let was_continued = continued;
        continued = body.ends_with('-');
        if payload.trim() == "BEGIN ATOM" {
            in_atoms = true;
        } else if payload.trim() == "END ATOM" {
            in_atoms = false;
        } else if in_atoms && !payload.is_empty() && !was_continued {
            let atom = position;
            position += 1;
            if let Some((start, end, list)) = list_token(payload) {
                let offset = body.len() - payload.len();
                lists.insert(atom, list);
                out.push_str(&line[..offset + start]);
                out.push('*');
                out.push_str(&line[offset + end..]);
                continue;
            }
        }
        out.push_str(line);
    }
    Prepared {
        text: out,
        lists,
        attributes: BTreeMap::new(),
    }
}

/// The span and V3000 spelling of an atom record's list symbol, if it has one.
fn list_token(payload: &str) -> Option<(usize, usize, String)> {
    let id_end = payload.find(char::is_whitespace)?;
    let start = id_end + payload[id_end..].find(|c: char| !c.is_whitespace())?;
    let rest = &payload[start..];
    let (exclude, inner, len) = if let Some(quoted) = rest.strip_prefix('"') {
        let close = quoted.find('"')?;
        let body = quoted[..close].trim().strip_prefix("NOT")?.trim();
        (true, body, close + 2)
    } else if rest.starts_with('[') {
        let len = rest.find(char::is_whitespace).unwrap_or(rest.len());
        (false, &rest[..len], len)
    } else {
        return None;
    };
    let inner = inner.strip_prefix('[')?.strip_suffix(']')?;
    let symbols: Vec<&str> = inner
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .collect();
    (!symbols.is_empty()).then(|| (start, start + len, list_text(exclude, &symbols)))
}

fn atom_number(token: Option<&&str>) -> Option<usize> {
    token?.parse::<usize>().ok()?.checked_sub(1)
}

fn list_text(exclude: bool, symbols: &[&str]) -> String {
    let list = format!("[{}]", symbols.join(","));
    if exclude { format!("NOT {list}") } else { list }
}

/// `(exclude, symbols)` of an [`ATOM_LIST_PROPERTY`] value.
fn parse_list(value: &str) -> Option<(bool, Vec<&str>)> {
    let (exclude, list) = match value.strip_prefix("NOT") {
        Some(rest) => (true, rest.trim()),
        None => (false, value.trim()),
    };
    let inner = list.strip_prefix('[')?.strip_suffix(']')?;
    let symbols: Vec<&str> = inner.split(',').map(str::trim).collect();
    symbols
        .iter()
        .all(|s| !s.is_empty() && s.len() <= 3)
        .then_some((exclude, symbols))
}

/// Atoms whose list the writer can place: still a wildcard, valid list.
fn placeable(doc: &AnnotatedMolecule, omitted: &mut Vec<Omission>) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    for i in 0..doc.molecule().atom_count() {
        let idx = AtomIdx(i as u32);
        let Some(value) = doc.atom_property(idx, ATOM_LIST_PROPERTY) else {
            continue;
        };
        let atom = doc.molecule().atom(idx);
        if atom.wildcard
            && doc.molecule().wildcard_label(idx).is_none()
            && parse_list(value).is_some()
        {
            out.push((i, value.to_owned()));
        } else {
            note(omitted, Omission::AtomProperty(ATOM_LIST_PROPERTY.into()));
        }
    }
    out
}

/// Write the atom lists into a V3000 block from the CTfile writer, whose
/// list atoms are written as `*`.
pub(super) fn place_v3000(
    text: &str,
    doc: &AnnotatedMolecule,
    omitted: &mut Vec<Omission>,
) -> String {
    let lists: BTreeMap<usize, String> = placeable(doc, omitted).into_iter().collect();
    if lists.is_empty() {
        return text.to_owned();
    }
    let mut out = String::with_capacity(text.len() + 16 * lists.len());
    let mut in_atoms = false;
    for line in text.split_inclusive('\n') {
        let payload = line.strip_prefix("M  V30 ").unwrap_or("");
        if payload.trim_end() == "BEGIN ATOM" {
            in_atoms = true;
        } else if payload.trim_end() == "END ATOM" {
            in_atoms = false;
        } else if in_atoms {
            let mut tokens = payload.splitn(3, ' ');
            if let (Some(id), Some("*"), Some(rest)) = (tokens.next(), tokens.next(), tokens.next())
                && let Some(list) = id
                    .parse::<usize>()
                    .ok()
                    .and_then(|id| id.checked_sub(1))
                    .and_then(|atom| lists.get(&atom))
            {
                let symbol = match list.strip_prefix("NOT ") {
                    Some(list) => format!("\"NOT {list}\""),
                    None => list.clone(),
                };
                let _ = write!(out, "M  V30 {id} {symbol} {rest}");
                continue;
            }
        }
        out.push_str(line);
    }
    out
}

/// Write the atom lists (`L` + `M  ALS`) and the `SUBST`/`RBCNT`/`UNSAT`
/// attributes (`M  SUB`/`RBC`/`UNS`) into a V2000 block from the CTfile
/// writer.
pub(super) fn place_v2000(
    text: &str,
    doc: &AnnotatedMolecule,
    omitted: &mut Vec<Omission>,
) -> String {
    let lists = placeable(doc, omitted);
    let mut extra = String::new();
    for (atom, list) in &lists {
        let (exclude, symbols) = parse_list(list).expect("placeable lists parse");
        let _ = write!(
            extra,
            "M  ALS {:>3}{:>3} {} ",
            atom + 1,
            symbols.len(),
            if exclude { 'T' } else { 'F' }
        );
        for symbol in symbols {
            let _ = write!(extra, "{symbol:<4}");
        }
        extra.push('\n');
    }
    for (prefix, key) in V2000_QUERY_LINES {
        let entries: Vec<(usize, &str)> = (0..doc.molecule().atom_count())
            .filter_map(|i| {
                let raw = doc.atom_property(AtomIdx(i as u32), V3000_ATTRIBUTES_PROPERTY)?;
                raw.split_whitespace()
                    .find_map(|t| t.strip_prefix(key)?.strip_prefix('='))
                    .map(|v| (i + 1, v))
            })
            .collect();
        for chunk in entries.chunks(8) {
            let _ = write!(extra, "{prefix}{:>3}", chunk.len());
            for (atom, value) in chunk {
                let _ = write!(extra, " {atom:>3} {value:>3}");
            }
            extra.push('\n');
        }
    }
    let mut out = String::with_capacity(text.len() + extra.len());
    let list_atoms: Vec<usize> = lists.iter().map(|(atom, _)| *atom).collect();
    for (i, line) in text.split_inclusive('\n').enumerate() {
        if line.starts_with("M  END") {
            out.push_str(&extra);
        }
        if i >= 4 && list_atoms.contains(&(i - 4)) && line.get(31..34) == Some("*  ") {
            out.push_str(&line[..31]);
            out.push_str("L  ");
            out.push_str(&line[34..]);
        } else {
            out.push_str(line);
        }
    }
    out
}

/// Whether a `ctfile:v3000` atom property holds only attributes a V2000
/// block also has (`SUBST`, `RBCNT`, `UNSAT`).
pub(super) fn v2000_carries(raw: &str) -> bool {
    raw.split_whitespace().all(|token| {
        ["SUBST=", "RBCNT=", "UNSAT="]
            .iter()
            .any(|key| token.starts_with(key))
    })
}
