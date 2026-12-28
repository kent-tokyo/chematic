//! Compare published GHS evidence by subject and endpoint.
use super::{ChangeArea::Ghs, Changes, Impact, group, subject_key};
use crate::Document;
use chematic_ghs::{Comparison, compare as compare_raw, endpoint_key};
use std::collections::{BTreeMap, BTreeSet};

fn endpoints(d: &Document) -> BTreeMap<String, Vec<String>> {
    group(d.ghs.iter().flat_map(|h| {
        let subject = subject_key(d, &h.subject);
        h.record.classifications.iter().map(move |c| {
            let endpoint = endpoint_key(&c.endpoint)
                .map_or_else(|| c.endpoint.trim().to_string(), str::to_string);
            (format!("ghs.{subject}.{endpoint}"), c.raw.clone())
        })
    }))
}

/// Hazard and precautionary codes, pictograms and signal words per subject.
fn labels(d: &Document) -> BTreeMap<String, BTreeSet<String>> {
    let mut found: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for h in &d.ghs {
        let subject = subject_key(d, &h.subject);
        for c in h
            .record
            .classifications
            .iter()
            .filter(|c| c.label_elements_reported)
        {
            let set = found.entry(format!("ghs.{subject}.label")).or_default();
            let statements = c
                .hazard_statements
                .iter()
                .chain(&c.precautionary_statements);
            set.extend(statements.map(|s| s.code.clone()));
            set.extend(c.pictograms.iter().cloned());
            set.extend(c.signal_words.iter().map(|w| signal(w)));
        }
    }
    found
}

fn signal(word: &str) -> String {
    match word {
        "危険" => "Danger".into(),
        "警告" => "Warning".into(),
        other => other.into(),
    }
}

/// The least certain way in which two sets of published values differ.
fn difference(old: &[String], new: &[String]) -> Option<Comparison> {
    let mut worst = None;
    let rank = |c: Comparison| match c {
        Comparison::Different => 3,
        Comparison::Undetermined => 2,
        Comparison::QualifierDiffers => 1,
        _ => 0,
    };
    for (from, to) in [(old, new), (new, old)] {
        for value in from {
            let best = to
                .iter()
                .map(|other| compare_raw(value, other))
                .min_by_key(|&c| rank(c))?;
            if rank(best) > worst.map_or(0, rank) {
                worst = Some(best);
            }
        }
    }
    worst
}

pub(super) fn compare(old: &Document, new: &Document, out: &mut Changes) {
    let (a, b) = (endpoints(old), endpoints(new));
    let keys: BTreeSet<_> = a.keys().chain(b.keys()).collect();
    for key in keys {
        let join = |v: &Vec<String>| v.join(" | ");
        let (x, y) = (a.get(key), b.get(key));
        let text = (x.map(join), y.map(join));
        let (code, impact) = match (x, y) {
            (Some(x), Some(y)) => {
                let written = |v: &[String]| v.iter().cloned().collect::<BTreeSet<_>>();
                if written(x) == written(y) {
                    continue;
                }
                match difference(x, y) {
                    None => ("ghs_notation_changed", Impact::Equivalent),
                    Some(Comparison::Different) => ("ghs_classification_changed", Impact::Review),
                    Some(Comparison::QualifierDiffers) => ("ghs_qualifier_changed", Impact::Review),
                    Some(_) => ("ghs_comparison_undetermined", Impact::Review),
                }
            }
            (Some(_), None) => ("ghs_endpoint_removed", Impact::Review),
            _ => ("ghs_endpoint_added", Impact::Review),
        };
        out.add(Ghs, code, key.as_str(), text.0, text.1, impact);
    }
    let (a, b) = (labels(old), labels(new));
    let keys: BTreeSet<_> = a.keys().chain(b.keys()).collect();
    for key in keys {
        let empty = BTreeSet::new();
        let (x, y) = (a.get(key).unwrap_or(&empty), b.get(key).unwrap_or(&empty));
        if x != y {
            let join =
                |v: &BTreeSet<String>| Some(v.iter().cloned().collect::<Vec<_>>().join(", "));
            out.add(
                Ghs,
                "ghs_label_changed",
                key.as_str(),
                join(x),
                join(y),
                Impact::Review,
            );
        }
    }
}
