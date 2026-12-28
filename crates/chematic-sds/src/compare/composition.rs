//! Pair components by CAS, then id, then name, only where the pairing is unique.
use super::{ChangeArea::Composition, Changes, Impact, group};
use crate::{Component, Document};
use chematic_resolver::normalize_name;

type Key = fn(&Component) -> Option<String>;

const KEYS: [Key; 3] = [
    |c| c.cas.clone(),
    |c| Some(c.id.clone()),
    |c| Some(normalize_name(&c.name)),
];

fn describe(c: &Component) -> String {
    let n = &c.concentration;
    let range = if n.min == n.max {
        format!("{}", n.min)
    } else {
        format!("{}-{}", n.min, n.max)
    };
    let basis = match n.basis {
        crate::Basis::MassPercent => "mass%",
        crate::Basis::VolumePercent => "vol%",
        crate::Basis::MolePercent => "mol%",
    };
    format!("{range} {basis}")
}

fn label(c: &Component) -> String {
    c.cas.clone().unwrap_or_else(|| normalize_name(&c.name))
}

fn pair(a: &Component, b: &Component, out: &mut Changes) {
    let path = format!("composition.{}", label(b));
    let changed = |x: &str, y: &str| (Some(x.to_string()), Some(y.to_string()));
    if a.cas != b.cas {
        let (x, y) = (a.cas.clone(), b.cas.clone());
        out.add(
            Composition,
            "component_identity_changed",
            &path,
            x,
            y,
            Impact::Review,
        );
    }
    if normalize_name(&a.name) != normalize_name(&b.name) {
        let (x, y) = changed(&a.name, &b.name);
        out.add(
            Composition,
            "component_name_changed",
            &path,
            x,
            y,
            Impact::Review,
        );
    }
    let (x, y) = (&a.concentration, &b.concentration);
    let code = if x.basis != y.basis {
        Some("concentration_basis_changed")
    } else if x.min != y.min || x.max != y.max {
        Some("concentration_changed")
    } else {
        None
    };
    if let Some(code) = code {
        let (x, y) = changed(&describe(a), &describe(b));
        out.add(Composition, code, &path, x, y, Impact::Review);
    }
    if a.identity_note.trim() != b.identity_note.trim() {
        let (x, y) = changed(&a.identity_note, &b.identity_note);
        out.add(
            Composition,
            "component_identity_note_changed",
            &path,
            x,
            y,
            Impact::Review,
        );
    }
}

pub(super) fn compare(old: &Document, new: &Document, out: &mut Changes) {
    if old.composition.complete != new.composition.complete {
        let text = |d: &Document| Some(d.composition.complete.to_string());
        let code = "composition_completeness_changed";
        out.add(
            Composition,
            code,
            "composition.complete",
            text(old),
            text(new),
            Impact::Review,
        );
    }
    let mut left: Vec<&Component> = old.composition.components.iter().collect();
    let mut right: Vec<&Component> = new.composition.components.iter().collect();
    for key in KEYS {
        let olds = group(left.iter().filter_map(|c| Some((key(c)?, *c))));
        let news = group(right.iter().filter_map(|c| Some((key(c)?, *c))));
        for (name, a) in &olds {
            let Some(b) = news.get(name) else { continue };
            if let ([a], [b]) = (a.as_slice(), b.as_slice()) {
                pair(a, b, out);
                left.retain(|c| !std::ptr::eq(*c, *a));
                right.retain(|c| !std::ptr::eq(*c, *b));
            }
        }
    }
    leftovers(&left, &right, out);
}

/// Unpaired rows. Rows sharing a CAS or name on both sides are ambiguous, not
/// added and removed.
fn leftovers(left: &[&Component], right: &[&Component], out: &mut Changes) {
    let shared = |c: &Component, other: &[&Component]| {
        other.iter().any(|o| {
            (c.cas.is_some() && c.cas == o.cas)
                || normalize_name(&c.name) == normalize_name(&o.name)
        })
    };
    for (rows, other, removed) in [(left, right, true), (right, left, false)] {
        let mut rows: Vec<_> = rows.to_vec();
        rows.sort_by_key(|c| (label(c), describe(c)));
        for c in rows {
            let path = format!("composition.{}", label(c));
            let text = Some(format!("{} {}", c.name, describe(c)));
            let (x, y) = if removed { (text, None) } else { (None, text) };
            let code = if shared(c, other) {
                "component_ambiguous"
            } else if removed {
                "component_removed"
            } else {
                "component_added"
            };
            out.add(Composition, code, path, x, y, Impact::Review);
        }
    }
}
