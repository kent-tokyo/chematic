//! V3000 `SGROUP` block and opaque atom/bond attributes <-> the document.

use std::collections::HashMap;
use std::fmt::Write as _;

use chematic_core::annotated::{AnnotatedMolecule, SGroup, SGroupIndexField, SourceRef};
use chematic_core::{AtomIdx, BondIdx};

use super::{
    AnnotatedIoError, ENDPOINTS_PROPERTY, Omission, ReadDoc, V3000_ATTRIBUTES_PROPERTY,
    push_sgroup, sgroup_error, source_atom_lookup,
};
use crate::mol2000::MolMetadata;

const PREFIX: &str = "M  V30 ";
/// Payload width before a writer continues a logical line with `-`.
const WRAP: usize = 80 - PREFIX.len();
/// Field values that are always strings, even when they start with `(`.
const STRING_KEYS: &[&str] = &[
    "LABEL",
    "FIELDNAME",
    "FIELDINFO",
    "FIELDDISP",
    "FIELDDATA",
    "QUERYTYPE",
    "QUERYOP",
    "CLASS",
    "SUBTYPE",
    "CONNECT",
    "MULT",
    "BRKTYP",
    "ESTATE",
    "COMPNO",
    "SEQID",
];

/// Source atom / bond ids of the first CTAB, in file order, plus the
/// logical `SGROUP` lines with their 1-based line numbers.
pub(super) struct CtabIds {
    atoms: HashMap<u32, AtomIdx>,
    bonds: HashMap<u32, BondIdx>,
    sgroups: Vec<(usize, String)>,
}

#[derive(Clone, Copy, PartialEq)]
enum Block {
    None,
    Atom,
    Bond,
    SGroup,
}

pub(super) fn ctab_ids(input: &str) -> CtabIds {
    let mut ids = CtabIds {
        atoms: HashMap::new(),
        bonds: HashMap::new(),
        sgroups: Vec::new(),
    };
    let mut block = Block::None;
    let mut seen_sgroups = false;
    for (line_no, payload) in logical_lines(input) {
        let mut tokens = payload.split_whitespace();
        let first = tokens.next().unwrap_or("");
        let second = tokens.next().unwrap_or("");
        match (first, second) {
            ("BEGIN", "ATOM") if ids.atoms.is_empty() => block = Block::Atom,
            ("BEGIN", "BOND") if ids.bonds.is_empty() => block = Block::Bond,
            ("BEGIN", "SGROUP") if !seen_sgroups => {
                seen_sgroups = true;
                block = Block::SGroup;
            }
            ("END", _) => block = Block::None,
            _ => match block {
                Block::Atom => {
                    if let Ok(id) = first.parse() {
                        let next = AtomIdx(ids.atoms.len() as u32);
                        ids.atoms.insert(id, next);
                    }
                }
                Block::Bond => {
                    if let Ok(id) = first.parse() {
                        let next = BondIdx(ids.bonds.len() as u32);
                        ids.bonds.insert(id, next);
                    }
                }
                Block::SGroup => ids.sgroups.push((line_no, payload)),
                Block::None => {}
            },
        }
    }
    ids
}

/// `M  V30` payloads with `-` continuations joined literally (the hyphen is
/// dropped and the next payload appended as is), as the CTfile specification,
/// RDKit and the core V3000 reader do.
fn logical_lines(input: &str) -> Vec<(usize, String)> {
    let mut out: Vec<(usize, String)> = Vec::new();
    let mut open = false;
    for (index, raw) in input.lines().enumerate() {
        let Some(payload) = raw.trim_end_matches('\r').strip_prefix(PREFIX) else {
            open = false;
            continue;
        };
        let (text, continues) = match payload.strip_suffix('-') {
            Some(head) => (head, true),
            None => (payload, false),
        };
        match out.last_mut() {
            Some((_, line)) if open => line.push_str(text),
            _ => out.push((index + 1, text.to_owned())),
        }
        open = continues;
    }
    out
}

/// Split a V3000 record at whitespace outside parentheses and quotes.
fn tokens(line: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut depth, mut quoted, mut start) = (0usize, false, None);
    for (i, ch) in line.char_indices() {
        if ch.is_whitespace() && depth == 0 && !quoted {
            if let Some(s) = start.take() {
                out.push(&line[s..i]);
            }
            continue;
        }
        start.get_or_insert(i);
        match ch {
            '"' => quoted = !quoted,
            '(' if !quoted => depth += 1,
            ')' if !quoted => depth = depth.saturating_sub(1),
            _ => {}
        }
    }
    if let Some(s) = start {
        out.push(&line[s..]);
    }
    out
}

fn unquote(value: &str) -> String {
    match value.strip_prefix('"').and_then(|v| v.strip_suffix('"')) {
        Some(inner) if value.len() >= 2 => inner.replace("\"\"", "\""),
        _ => value.to_owned(),
    }
}

/// `(n v1 ... vn)` list values.
fn list(value: &str, line: usize) -> Result<Vec<u32>, AnnotatedIoError> {
    let inner = value
        .strip_prefix('(')
        .and_then(|v| v.strip_suffix(')'))
        .ok_or_else(|| {
            sgroup_error(
                line,
                format!("expected a (count ...) list, found {value:?}"),
            )
        })?;
    let mut values = inner.split_whitespace().map(|t| {
        t.parse::<u32>()
            .map_err(|_| sgroup_error(line, format!("non-integer list entry {t:?}")))
    });
    let count = values.next().transpose()?.unwrap_or(0) as usize;
    let rest: Vec<u32> = values.collect::<Result<_, _>>()?;
    if rest.len() != count {
        return Err(sgroup_error(
            line,
            format!("list declares {count} entries but has {}", rest.len()),
        ));
    }
    Ok(rest)
}

/// Raw (non-integer) list entries, e.g. `SAP=(3 a lv id)`.
fn raw_list(value: &str) -> Vec<&str> {
    value
        .strip_prefix('(')
        .and_then(|v| v.strip_suffix(')'))
        .map(|inner| inner.split_whitespace().skip(1).collect())
        .unwrap_or_default()
}

impl CtabIds {
    fn atom(&self, id: u32, line: usize) -> Result<AtomIdx, AnnotatedIoError> {
        self.atoms
            .get(&id)
            .copied()
            .ok_or_else(|| sgroup_error(line, format!("unknown atom id {id}")))
    }
    fn bond(&self, id: u32, line: usize) -> Result<BondIdx, AnnotatedIoError> {
        self.bonds
            .get(&id)
            .copied()
            .ok_or_else(|| sgroup_error(line, format!("unknown bond id {id}")))
    }
}

/// Move the reader's opaque atom / bond attributes onto atom / bond
/// properties, and haptic `ENDPTS` onto source atom indices.
pub(super) fn attach_attributes(read: &mut ReadDoc) -> Result<(), AnnotatedIoError> {
    let n = read.doc.molecule().atom_count() as u32;
    let m = read.doc.molecule().bond_count() as u32;
    for (order, raw) in std::mem::take(&mut read.metadata.v3000_atom_properties) {
        if (1..=n).contains(&order) && !raw.trim().is_empty() {
            read.doc
                .set_atom_property(AtomIdx(order - 1), V3000_ATTRIBUTES_PROPERTY, raw.trim());
        }
    }
    for (order, raw) in std::mem::take(&mut read.metadata.v3000_bond_properties) {
        if !(1..=m).contains(&order) {
            continue;
        }
        let bond = BondIdx(order - 1);
        let (rest, endpoints) = split_endpoints(&raw);
        if let Some(atoms) = endpoints {
            // The reader already renumbered ENDPTS to sequential ids, which
            // equal the fresh document's source indices plus one.
            let text: Vec<String> = atoms.iter().map(|a| (a - 1).to_string()).collect();
            read.doc
                .set_bond_property(bond, ENDPOINTS_PROPERTY, text.join(" "));
        }
        if !rest.trim().is_empty() {
            read.doc
                .set_bond_property(bond, V3000_ATTRIBUTES_PROPERTY, rest.trim());
        }
    }
    Ok(())
}

/// Split `ENDPTS=(n a ...)` out of a bond attribute string.
fn split_endpoints(raw: &str) -> (String, Option<Vec<u32>>) {
    let mut rest = Vec::new();
    let mut endpoints = None;
    for token in tokens(raw) {
        match token.strip_prefix("ENDPTS=") {
            Some(value) if endpoints.is_none() => match list(value, 0) {
                Ok(atoms) if atoms.iter().all(|&a| a > 0) => endpoints = Some(atoms),
                _ => rest.push(token),
            },
            _ => rest.push(token),
        }
    }
    (rest.join(" "), endpoints)
}

/// Parse the `SGROUP` block into typed S-groups.
pub(super) fn read_sgroups(read: &mut ReadDoc, ids: &CtabIds) -> Result<(), AnnotatedIoError> {
    let mut index_of_id: HashMap<u32, usize> = HashMap::new();
    let mut defaults: Vec<&str> = Vec::new();
    for (line_no, payload) in &ids.sgroups {
        let line_no = *line_no;
        let mut t = tokens(payload);
        if t.first() == Some(&"DEFAULT") {
            // `M  V30 DEFAULT KEY=VALUE ...` supplies values for later
            // records that leave the key out (CTfile; RDKit reads it so).
            defaults = t[1..].to_vec();
            continue;
        }
        for field in &defaults {
            let key = field.split('=').next().unwrap_or_default();
            if !t
                .iter()
                .skip(3)
                .any(|token| token.split('=').next() == Some(key))
            {
                t.push(field);
            }
        }
        let [id, kind, ext, rest @ ..] = &t[..] else {
            return Err(sgroup_error(
                line_no,
                "SGROUP line needs id, type and external index",
            ));
        };
        let id: u32 = id
            .parse()
            .map_err(|_| sgroup_error(line_no, format!("bad SGROUP id {id:?}")))?;
        let mut group = SGroup {
            kind: (*kind).to_owned(),
            atoms: Vec::new(),
            bonds: Vec::new(),
            parent: None,
            fields: Vec::new(),
        };
        group.fields.push(("EXTINDEX".into(), (*ext).to_owned()));
        let mut refs = Vec::new();
        for token in rest {
            let Some((key, value)) = token.split_once('=') else {
                return Err(sgroup_error(
                    line_no,
                    format!("expected KEY=VALUE, found {token:?}"),
                ));
            };
            read_keyword(
                ids,
                &index_of_id,
                &mut group,
                &mut refs,
                key,
                value,
                line_no,
            )?;
        }
        let index = read.doc.sgroups().len();
        if index_of_id.insert(id, index).is_some() {
            return Err(sgroup_error(line_no, format!("duplicate SGROUP id {id}")));
        }
        push_sgroup(&mut read.doc, group, refs, line_no)?;
    }
    Ok(())
}

fn read_keyword(
    ids: &CtabIds,
    index_of_id: &HashMap<u32, usize>,
    group: &mut SGroup,
    refs: &mut Vec<SGroupIndexField>,
    key: &str,
    value: &str,
    line: usize,
) -> Result<(), AnnotatedIoError> {
    let atoms = |values: Vec<u32>| -> Result<Vec<AtomIdx>, AnnotatedIoError> {
        values.into_iter().map(|v| ids.atom(v, line)).collect()
    };
    let bonds = |values: Vec<u32>| -> Result<Vec<BondIdx>, AnnotatedIoError> {
        values.into_iter().map(|v| ids.bond(v, line)).collect()
    };
    let field =
        |key: &str, atoms: Vec<Option<AtomIdx>>, bonds: Vec<Option<BondIdx>>, text: String| {
            SGroupIndexField {
                key: key.to_owned(),
                atoms,
                bonds,
                text,
            }
        };
    match key {
        "ATOMS" => group.atoms.extend(atoms(list(value, line)?)?),
        "XBONDS" => group.bonds.extend(bonds(list(value, line)?)?),
        "PARENT" => {
            let parent: u32 = value
                .parse()
                .map_err(|_| sgroup_error(line, format!("bad PARENT {value:?}")))?;
            let slot = index_of_id.get(&parent).ok_or_else(|| {
                sgroup_error(line, format!("PARENT {parent} must be an earlier S-group"))
            })?;
            group.parent = Some(*slot);
        }
        "PATOMS" => {
            let a = atoms(list(value, line)?)?.into_iter().map(Some).collect();
            refs.push(field(key, a, Vec::new(), String::new()));
        }
        "CBONDS" | "XBHEAD" | "XBCORR" => {
            let b = bonds(list(value, line)?)?.into_iter().map(Some).collect();
            refs.push(field(key, Vec::new(), b, String::new()));
        }
        "SAP" => {
            let entries = raw_list(value);
            let [atom, leaving, id] = entries[..] else {
                return Err(sgroup_error(
                    line,
                    format!("SAP needs (3 atom leaving id), found {value}"),
                ));
            };
            let atom_id: u32 = atom
                .parse()
                .map_err(|_| sgroup_error(line, "bad SAP atom"))?;
            let leaving: u32 = leaving
                .parse()
                .map_err(|_| sgroup_error(line, "bad SAP leaving atom"))?;
            let leaving = match leaving {
                0 => None,
                l => Some(ids.atom(l, line)?),
            };
            let a = vec![Some(ids.atom(atom_id, line)?), leaving];
            refs.push(field(key, a, Vec::new(), unquote(id)));
        }
        "CSTATE" => {
            let entries = raw_list(value);
            let [bond, x, y, z] = entries[..] else {
                return Err(sgroup_error(
                    line,
                    format!("CSTATE needs (4 bond x y z), found {value}"),
                ));
            };
            let bond: u32 = bond
                .parse()
                .map_err(|_| sgroup_error(line, "bad CSTATE bond"))?;
            let b = vec![Some(ids.bond(bond, line)?)];
            refs.push(field(key, Vec::new(), b, format!("{x} {y} {z}")));
        }
        // A list split over continuation lines may carry doubled spaces.
        _ if value.starts_with('(') => {
            let list = value.split_whitespace().collect::<Vec<_>>().join(" ");
            group.fields.push((key.to_owned(), list));
        }
        _ => group.fields.push((key.to_owned(), unquote(value))),
    }
    Ok(())
}

// ---- writing --------------------------------------------------------------

/// Fill the V3000 writer's opaque channels from the document.
pub(super) fn fill_metadata(
    doc: &AnnotatedMolecule,
    metadata: &mut MolMetadata,
    omitted: &mut Vec<Omission>,
) -> Result<(), AnnotatedIoError> {
    let mol = doc.molecule();
    for i in 0..mol.atom_count() as u32 {
        if let Some(raw) = doc.atom_property(AtomIdx(i), V3000_ATTRIBUTES_PROPERTY) {
            metadata.v3000_atom_properties.push((i + 1, raw.to_owned()));
        }
    }
    let sources = source_atom_lookup(doc);
    for i in 0..mol.bond_count() as u32 {
        let bond = BondIdx(i);
        let mut parts: Vec<String> = Vec::new();
        if let Some(raw) = doc.bond_property(bond, V3000_ATTRIBUTES_PROPERTY) {
            parts.push(raw.to_owned());
        }
        if let Some(text) = doc.bond_property(bond, ENDPOINTS_PROPERTY) {
            match endpoints(doc, bond, text, &sources) {
                Some(atoms) => parts.push(atoms),
                None => {
                    let entry = Omission::BondProperty(ENDPOINTS_PROPERTY.to_owned());
                    if !omitted.contains(&entry) {
                        omitted.push(entry);
                    }
                }
            }
        }
        if !parts.is_empty() {
            metadata
                .v3000_bond_properties
                .push((i + 1, parts.join(" ")));
        }
    }
    for (i, g) in doc.sgroups().iter().enumerate() {
        let line = sgroup_line(doc, i, g, omitted);
        metadata.v3000_sgroups.push(wrap(&line));
    }
    Ok(())
}

/// `ENDPTS=(...)` for the current atoms, or `None` when one was removed.
fn endpoints(
    doc: &AnnotatedMolecule,
    bond: BondIdx,
    text: &str,
    sources: &HashMap<SourceRef, u32>,
) -> Option<String> {
    let input = doc.bond_source(bond).map_or(0, |s| s.input);
    let mut ids = Vec::new();
    for token in text.split_whitespace() {
        let index: u32 = token.parse().ok()?;
        ids.push(sources.get(&SourceRef { input, index })? + 1);
    }
    Some(format!("ENDPTS={}", count_list(&ids)))
}

fn count_list(values: &[u32]) -> String {
    let mut s = format!("({}", values.len());
    for v in values {
        let _ = write!(s, " {v}");
    }
    s.push(')');
    s
}

fn quote(key: &str, value: &str) -> String {
    let is_list = value.starts_with('(') && value.ends_with(')') && !STRING_KEYS.contains(&key);
    let plain = !value.is_empty() && !value.contains(|c: char| c.is_whitespace() || c == '"');
    if is_list || (plain && !value.starts_with('(')) {
        value.to_owned()
    } else {
        format!("\"{}\"", value.replace('"', "\"\""))
    }
}

fn sgroup_line(
    doc: &AnnotatedMolecule,
    i: usize,
    g: &SGroup,
    omitted: &mut Vec<Omission>,
) -> String {
    let id = i + 1;
    let ext = g
        .fields
        .iter()
        .find(|(k, _)| k == "EXTINDEX")
        .map_or_else(|| id.to_string(), |(_, v)| v.clone());
    let mut line = format!("{id} {} {ext}", g.kind);
    // Always write ATOMS, as `(0)` for an S-group without atoms (a DAT
    // group on the whole molecule): the V3000 reader requires the keyword.
    let atoms: Vec<u32> = g.atoms.iter().map(|a| a.0 + 1).collect();
    let _ = write!(line, " ATOMS={}", count_list(&atoms));
    if !g.bonds.is_empty() {
        let bonds: Vec<u32> = g.bonds.iter().map(|b| b.0 + 1).collect();
        let _ = write!(line, " XBONDS={}", count_list(&bonds));
    }
    if let Some(p) = g.parent {
        let _ = write!(line, " PARENT={}", p + 1);
    }
    for (key, value) in &g.fields {
        if key == "EXTINDEX" {
            continue;
        }
        // FIELDTYPE is a V2000 `M  SDT` column with no V3000 keyword.
        if key.starts_with("V2000:") || key == "FIELDTYPE" {
            omitted.push(Omission::SGroupField {
                sgroup: i,
                key: key.clone(),
            });
            continue;
        }
        let _ = write!(line, " {key}={}", quote(key, value));
    }
    index_fields(&mut line, doc, i, omitted);
    line
}

fn index_fields(line: &mut String, doc: &AnnotatedMolecule, i: usize, omitted: &mut Vec<Omission>) {
    for f in doc.sgroup_index_fields(i) {
        match f.key.as_str() {
            "PATOMS" => {
                super::note_removed_entries(omitted, i, &f.key, &f.atoms);
                let atoms: Vec<u32> = f.atoms.iter().flatten().map(|a| a.0 + 1).collect();
                if !atoms.is_empty() {
                    let _ = write!(line, " PATOMS={}", count_list(&atoms));
                }
            }
            "CBONDS" | "XBHEAD" => {
                super::note_removed_entries(omitted, i, &f.key, &f.bonds);
                let bonds: Vec<u32> = f.bonds.iter().flatten().map(|b| b.0 + 1).collect();
                if !bonds.is_empty() {
                    let _ = write!(line, " {}={}", f.key, count_list(&bonds));
                }
            }
            "XBCORR" => {
                let pairs = super::v2000::surviving_pairs(&f.bonds);
                if pairs.len() * 2 != f.bonds.len() {
                    super::note(
                        omitted,
                        Omission::RemovedReference {
                            sgroup: i,
                            key: "XBCORR".into(),
                        },
                    );
                }
                if !pairs.is_empty() {
                    let _ = write!(line, " XBCORR={}", count_list(&pairs.concat()));
                }
            }
            "SAP" => match f.atoms.first().copied().flatten() {
                Some(atom) => {
                    let leaving = f.atoms.get(1).copied().flatten().map_or(0, |a| a.0 + 1);
                    let id = quote("SAP", &f.text);
                    let _ = write!(line, " SAP=(3 {} {leaving} {id})", atom.0 + 1);
                }
                None => super::note(
                    omitted,
                    Omission::RemovedReference {
                        sgroup: i,
                        key: "SAP".into(),
                    },
                ),
            },
            "CSTATE" => match f.bonds.first().copied().flatten() {
                Some(bond) => {
                    let _ = write!(line, " CSTATE=(4 {} {})", bond.0 + 1, f.text);
                }
                None => super::note(
                    omitted,
                    Omission::RemovedReference {
                        sgroup: i,
                        key: "CSTATE".into(),
                    },
                ),
            },
            _ => omitted.push(Omission::SGroupField {
                sgroup: i,
                key: f.key.clone(),
            }),
        }
    }
}

/// Continue long payloads on further `M  V30` lines so each physical line
/// stays within 80 columns (unless one token is longer). Lines break only
/// between tokens outside quotes, and the separating space stays before the
/// `-`, so readers that join continuations literally (the specification,
/// RDKit, chematic) and readers that insert a space see the same tokens.
fn wrap(line: &str) -> String {
    let mut out = String::with_capacity(line.len() + 16);
    let mut width = 0usize;
    let mut quoted = false;
    let mut segment = String::new();
    for ch in line.chars() {
        if ch == '"' {
            quoted = !quoted;
        }
        if ch == ' ' && !quoted {
            flush_segment(&mut segment, &mut out, &mut width);
        } else {
            segment.push(ch);
        }
    }
    flush_segment(&mut segment, &mut out, &mut width);
    out
}

fn flush_segment(segment: &mut String, out: &mut String, width: &mut usize) {
    if segment.is_empty() {
        return;
    }
    if *width > 0 && *width + 1 + segment.len() + 2 > WRAP {
        out.push_str(" -\n");
        out.push_str(PREFIX);
        *width = 0;
    } else if *width > 0 {
        out.push(' ');
        *width += 1;
    }
    out.push_str(segment);
    *width += segment.len();
    segment.clear();
}

#[cfg(test)]
mod input_contract_tests {
    use super::*;

    #[test]
    fn v3000_lists_and_continuations_validate_input() {
        assert_eq!(list("(2 10 20)", 7).unwrap(), vec![10, 20]);
        for invalid in ["2 10 20", "(2 10)", "(1 nope)", "(0 1)"] {
            assert!(list(invalid, 7).is_err(), "{invalid}");
        }
        assert_eq!(
            split_endpoints("CFG=1 ENDPTS=(2 4 8)"),
            ("CFG=1".to_owned(), Some(vec![4, 8]))
        );
        assert_eq!(
            split_endpoints("ENDPTS=(2 0 8)"),
            ("ENDPTS=(2 0 8)".to_owned(), None)
        );
        let input = "M  V30 BEGIN ATOM\nM  V30 10 C 0 -\nM  V30 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 20 1 10 10\nM  V30 END BOND\nM  V30 BEGIN SGROUP\nM  V30 1 SUP 0 ATOMS=(1 10)\nM  V30 END SGROUP\n";
        let ids = ctab_ids(input);
        assert_eq!(ids.atom(10, 1).unwrap(), AtomIdx(0));
        assert_eq!(ids.bond(20, 1).unwrap(), BondIdx(0));
        assert!(ids.atom(11, 1).is_err());
        assert!(ids.bond(21, 1).is_err());
        assert_eq!(ids.sgroups.len(), 1);
        assert_eq!(
            tokens("LABEL=\"two words\" ATOMS=(2 10 20)"),
            vec!["LABEL=\"two words\"", "ATOMS=(2 10 20)"]
        );
    }
}
