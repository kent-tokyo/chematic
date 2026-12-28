//! Properties compared as quantities, and supplied regulatory assertions.
use super::{ChangeArea, Changes, Impact, collapse, group, subject_key};
use crate::{
    Document, Property, QuantityComparison, RegulatoryClaim, compare_quantities, property_key,
};
use chematic_resolver::normalize_name;
use std::collections::{BTreeMap, BTreeSet};

fn properties_by_name(d: &Document) -> BTreeMap<String, Vec<&Property>> {
    group(d.properties.iter().map(|p| {
        let name = property_key(&p.name)
            .map_or_else(|| normalize_name(&p.name).to_lowercase(), str::to_string);
        (format!("properties.{}.{name}", p.section), p)
    }))
}

fn describe(p: &Property) -> String {
    let value = p.value.as_deref().unwrap_or("-");
    let unit = p.unit.as_deref().unwrap_or("");
    let conditions = collapse(&p.conditions);
    format!("{value} {unit} [{conditions}]")
}

fn property(a: &Property, b: &Property, path: &str, out: &mut Changes) {
    let mut add = |code: &str, x: String, y: String, impact| {
        out.add(ChangeArea::Property, code, path, Some(x), Some(y), impact);
    };
    if a.kind != b.kind {
        let (x, y) = (format!("{:?}", a.kind), format!("{:?}", b.kind));
        add("property_kind_changed", x, y, Impact::Review);
    }
    let method = |p: &Property| collapse(p.method.as_deref().unwrap_or(""));
    if method(a) != method(b) {
        add(
            "property_method_changed",
            method(a),
            method(b),
            Impact::Review,
        );
    }
    if collapse(&a.conditions) != collapse(&b.conditions) {
        let (x, y) = (describe(a), describe(b));
        add("property_conditions_changed", x, y, Impact::Review);
        return;
    }
    let (x, y) = (describe(a), describe(b));
    if x == y {
        return;
    }
    let text = |v: &Option<String>| v.clone().unwrap_or_default();
    let (va, ua) = (text(&a.value), text(&a.unit));
    let (vb, ub) = (text(&b.value), text(&b.unit));
    let (code, impact) = match compare_quantities(&va, &ua, &vb, &ub) {
        QuantityComparison::Equal | QuantityComparison::EqualWithinRounding => {
            ("property_notation_changed", Impact::Equivalent)
        }
        QuantityComparison::Different => ("property_value_changed", Impact::Review),
        QuantityComparison::Undetermined => ("property_comparison_undetermined", Impact::Review),
    };
    add(code, x, y, impact);
}

/// Pair same-named rows: directly when unique, otherwise by identical rows.
pub(super) fn properties(old: &Document, new: &Document, out: &mut Changes) {
    let (a, b) = (properties_by_name(old), properties_by_name(new));
    let keys: BTreeSet<_> = a.keys().chain(b.keys()).collect();
    for key in keys {
        let empty = Vec::new();
        let (x, y) = (a.get(key).unwrap_or(&empty), b.get(key).unwrap_or(&empty));
        if let ([x], [y]) = (x.as_slice(), y.as_slice()) {
            property(x, y, key, out);
            continue;
        }
        let written =
            |v: &[&Property]| -> BTreeSet<String> { v.iter().map(|p| describe(p)).collect() };
        let (x, y) = (written(x), written(y));
        for row in x.difference(&y) {
            let row = Some(row.clone());
            out.add(
                ChangeArea::Property,
                "property_removed",
                key.as_str(),
                row,
                None,
                Impact::Review,
            );
        }
        for row in y.difference(&x) {
            let row = Some(row.clone());
            out.add(
                ChangeArea::Property,
                "property_added",
                key.as_str(),
                None,
                row,
                Impact::Review,
            );
        }
    }
}

fn claims(d: &Document) -> BTreeMap<String, Vec<&RegulatoryClaim>> {
    group(d.regulations.iter().map(|c| {
        let law = format!("{:?}", c.law);
        (
            format!("regulations.{law}.{}", subject_key(d, &c.subject)),
            c,
        )
    }))
}

pub(super) fn regulations(old: &Document, new: &Document, out: &mut Changes) {
    let (a, b) = (claims(old), claims(new));
    let keys: BTreeSet<_> = a.keys().chain(b.keys()).collect();
    let written = |v: Option<&Vec<&RegulatoryClaim>>| -> BTreeSet<String> {
        v.into_iter()
            .flatten()
            .map(|c| {
                let rationale = collapse(&c.rationale);
                format!(
                    "{:?}, reviewed={}: {rationale}",
                    c.status, c.conditions_verified
                )
            })
            .collect()
    };
    for key in keys {
        let (x, y) = (written(a.get(key)), written(b.get(key)));
        if x == y {
            continue;
        }
        let code = match (x.is_empty(), y.is_empty()) {
            (true, _) => "regulatory_claim_added",
            (_, true) => "regulatory_claim_removed",
            _ => "regulatory_claim_changed",
        };
        let join = |v: BTreeSet<String>| {
            (!v.is_empty()).then(|| v.into_iter().collect::<Vec<_>>().join(" | "))
        };
        let (x, y) = (join(x), join(y));
        out.add(
            ChangeArea::Regulatory,
            code,
            key.as_str(),
            x,
            y,
            Impact::Review,
        );
    }
}
