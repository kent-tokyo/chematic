//! Meaning-aware comparison of two revisions of one SDS. A difference that
//! cannot be judged is reported for review, never as equivalent.
mod composition;
mod ghs;
mod values;

use crate::{Document, Subject, UnclassifiedValue};
use chematic_resolver::normalize_name;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum ChangeArea {
    Metadata,
    Product,
    Supplier,
    Composition,
    Ghs,
    Property,
    Regulatory,
    Section,
    Transport,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum Impact {
    /// Needs a person to look at it.
    Review,
    /// A record-keeping change.
    Administrative,
    /// Written differently, same value.
    Equivalent,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Change {
    pub area: ChangeArea,
    pub code: String,
    pub path: String,
    pub old: Option<String>,
    pub new: Option<String>,
    pub impact: Impact,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct Diff {
    pub old_revision: String,
    pub new_revision: String,
    pub requires_review: bool,
    pub changes: Vec<Change>,
}

pub(crate) struct Changes(Vec<Change>);

impl Changes {
    pub(crate) fn add(
        &mut self,
        area: ChangeArea,
        code: &str,
        path: impl Into<String>,
        old: Option<String>,
        new: Option<String>,
        impact: Impact,
    ) {
        self.0.push(Change {
            area,
            code: code.into(),
            path: path.into(),
            old,
            new,
            impact,
        });
    }

    /// Record a changed text field; whitespace-only edits are ignored.
    fn text(&mut self, area: ChangeArea, path: &str, old: &str, new: &str, impact: Impact) {
        if collapse(old) != collapse(new) {
            let code = format!("{}_changed", path.replace('.', "_"));
            self.add(
                area,
                &code,
                path,
                Some(old.into()),
                Some(new.into()),
                impact,
            );
        }
    }
}

fn collapse(text: &str) -> String {
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// Identity of a subject that survives renumbering of component ids.
fn subject_key(d: &Document, subject: &Subject) -> String {
    match subject {
        Subject::Product => "product".into(),
        Subject::Component { id } => d
            .composition
            .components
            .iter()
            .find(|c| &c.id == id)
            .map_or_else(
                || format!("component:{id}"),
                |c| {
                    c.cas.clone().map_or_else(
                        || format!("component:{}", normalize_name(&c.name)),
                        |cas| format!("component:{cas}"),
                    )
                },
            ),
    }
}

fn group<T>(items: impl Iterator<Item = (String, T)>) -> BTreeMap<String, Vec<T>> {
    let mut grouped: BTreeMap<String, Vec<T>> = BTreeMap::new();
    for (key, item) in items {
        grouped.entry(key).or_default().push(item);
    }
    grouped
}

fn metadata(old: &Document, new: &Document, out: &mut Changes) {
    use ChangeArea::{Metadata, Product, Supplier};
    use Impact::{Administrative, Review};
    out.text(
        Metadata,
        "revision",
        &old.revision,
        &new.revision,
        Administrative,
    );
    let (from, to) = (old.issued_on.to_string(), new.issued_on.to_string());
    out.text(Metadata, "issued_on", &from, &to, Administrative);
    if new.issued_on < old.issued_on {
        let code = "revision_date_order";
        out.add(
            Metadata,
            code,
            "issued_on",
            Some(from.clone()),
            Some(to),
            Review,
        );
    }
    if let Some(named) = &new.supersedes
        && new.revision != old.revision
        && named != &old.issued_on
    {
        let code = "supersedes_mismatch";
        let named = Some(named.to_string());
        out.add(Metadata, code, "supersedes", Some(from), named, Review);
    }
    out.text(Metadata, "language", &old.language, &new.language, Review);
    let (a, b) = (&old.jurisdiction, &new.jurisdiction);
    out.text(Metadata, "jurisdiction", a, b, Review);
    let (a, b) = (&old.product, &new.product);
    out.text(Product, "product.id", &a.id, &b.id, Review);
    out.text(Product, "product.name", &a.name, &b.name, Review);
    let cas = |c: &Option<String>| c.clone().unwrap_or_default();
    out.text(Product, "product.cas", &cas(&a.cas), &cas(&b.cas), Review);
    let (x, y) = (&a.recommended_uses, &b.recommended_uses);
    out.text(Product, "product.recommended_uses", x, y, Review);
    let (a, b) = (&old.supplier, &new.supplier);
    for (path, x, y) in [
        ("supplier.name", &a.name, &b.name),
        ("supplier.address", &a.address, &b.address),
        ("supplier.contact", &a.contact, &b.contact),
        (
            "supplier.emergency_contact",
            &a.emergency_contact,
            &b.emergency_contact,
        ),
    ] {
        out.text(Supplier, path, x, y, Administrative);
    }
}

fn sections(old: &Document, new: &Document, out: &mut Changes) {
    let same_language = old.language == new.language;
    for number in 1..=16u8 {
        let find = |d: &Document| d.sections.iter().find(|s| s.number == number).cloned();
        let path = format!("sections.{number}");
        match (find(old), find(new)) {
            (Some(a), Some(b)) => {
                if a.state != b.state {
                    let (x, y) = (format!("{:?}", a.state), format!("{:?}", b.state));
                    let code = "section_state_changed";
                    out.add(
                        ChangeArea::Section,
                        code,
                        &path,
                        Some(x),
                        Some(y),
                        Impact::Review,
                    );
                }
                if same_language && collapse(&a.text) != collapse(&b.text) {
                    let code = "section_text_changed";
                    let (x, y) = (Some(a.text), Some(b.text));
                    out.add(ChangeArea::Section, code, &path, x, y, Impact::Review);
                }
            }
            (a, b) if a.is_some() != b.is_some() => {
                let (x, y) = (a.map(|s| s.text), b.map(|s| s.text));
                let code = "section_presence_changed";
                out.add(ChangeArea::Section, code, &path, x, y, Impact::Review);
            }
            _ => {}
        }
    }
}

impl Changes {
    pub(crate) fn finish(self, old: &Document, new: &Document) -> Diff {
        Diff {
            old_revision: old.revision.clone(),
            new_revision: new.revision.clone(),
            requires_review: self.0.iter().any(|c| c.impact == Impact::Review),
            changes: self.0,
        }
    }
}

pub(crate) fn documents(
    old: &Document,
    new: &Document,
    unclassified: (&[UnclassifiedValue], &[UnclassifiedValue]),
) -> Changes {
    let mut out = Changes(Vec::new());
    metadata(old, new, &mut out);
    composition::compare(old, new, &mut out);
    ghs::compare(old, new, &mut out);
    values::properties((old, unclassified.0), (new, unclassified.1), &mut out);
    values::regulations(old, new, &mut out);
    sections(old, new, &mut out);
    out
}

/// Compare an earlier and a later revision.
pub fn compare(old: &Document, new: &Document) -> Diff {
    documents(old, new, (&[], &[])).finish(old, new)
}
