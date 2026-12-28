//! Differences in the structured details, added to the document comparison.
use super::{Details, StructuredDocument};
use crate::compare::{Changes, documents};
use crate::{ChangeArea, Diff, Impact};
use chematic_ghs::{Comparison, compare as compare_raw, endpoint_key};
use serde::Serialize;
use serde_json::Value;
use std::collections::BTreeMap;

/// Flatten one details member to `path -> text`; lists are compared as sets.
fn flatten<T: Serialize>(path: &str, value: &Option<T>) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    if let Some(Ok(Value::Object(map))) = value.as_ref().map(serde_json::to_value) {
        for (key, value) in map {
            let text = match value {
                Value::Null => continue,
                Value::String(s) => s,
                Value::Array(items) => {
                    let mut items: Vec<_> = items.iter().map(Value::to_string).collect();
                    if items.is_empty() {
                        continue;
                    }
                    items.sort();
                    items.join(", ")
                }
                other => other.to_string(),
            };
            out.insert(format!("{path}.{key}"), text);
        }
    }
    out
}

fn fields(
    area: ChangeArea,
    old: BTreeMap<String, String>,
    new: BTreeMap<String, String>,
    impact: Impact,
    out: &mut Changes,
) {
    let mut keys: Vec<_> = old.keys().chain(new.keys()).collect();
    keys.sort();
    keys.dedup();
    for key in keys {
        let (x, y) = (old.get(key), new.get(key));
        if x != y {
            out.add(
                area,
                "detail_changed",
                key.as_str(),
                x.cloned(),
                y.cloned(),
                impact,
            );
        }
    }
}

/// Section 2 classifications by endpoint, so that notation is not a change.
fn classes(x: &Details) -> BTreeMap<String, String> {
    x.hazard_summary
        .iter()
        .flat_map(|h| &h.classifications)
        .map(|c| {
            let key = endpoint_key(&c.endpoint).map_or_else(|| c.endpoint.clone(), str::to_string);
            (format!("details.hazard_summary.{key}"), c.category.clone())
        })
        .collect()
}

fn classifications(old: &Details, new: &Details, out: &mut Changes) {
    let (a, b) = (classes(old), classes(new));
    let mut keys: Vec<_> = a.keys().chain(b.keys()).collect();
    keys.sort();
    keys.dedup();
    for key in keys {
        let (x, y) = (a.get(key), b.get(key));
        let impact = match (x, y) {
            (Some(x), Some(y)) if x == y => continue,
            (Some(x), Some(y)) if compare_raw(x, y) == Comparison::Equivalent => Impact::Equivalent,
            _ => Impact::Review,
        };
        let code = "declared_classification_changed";
        out.add(
            ChangeArea::Ghs,
            code,
            key.as_str(),
            x.cloned(),
            y.cloned(),
            impact,
        );
    }
}

fn without_classes(x: &Details) -> BTreeMap<String, String> {
    let mut map = flatten("details.hazard_summary", &x.hazard_summary);
    map.remove("details.hazard_summary.classifications");
    map
}

fn components(x: &Details) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    if let Some(detail) = &x.composition {
        if let Some(kind) = detail.kind {
            let kind = format!("{kind:?}");
            out.insert("details.composition.kind".into(), kind);
        }
        for c in &detail.components {
            let path = format!("details.composition.{}", c.id);
            out.extend(flatten(&path, &Some(c)));
        }
    }
    out
}

fn designations(x: &Details) -> BTreeMap<String, String> {
    x.designations
        .iter()
        .map(|d| {
            let subject = d.component_id.as_deref().unwrap_or("product");
            let path = format!(
                "details.designations.{:?}.{subject}.{}",
                d.law, d.designation
            );
            let number = d.management_number.as_deref().unwrap_or("");
            (path, format!("listed={} {number}", d.listed))
        })
        .collect()
}

/// [`crate::compare`] plus the structured details.
pub fn compare_structured(old: &StructuredDocument, new: &StructuredDocument) -> Diff {
    use ChangeArea::{Composition, Ghs, Product, Regulatory, Transport};
    use Impact::{Administrative, Review};
    let (a, b) = (&old.details, &new.details);
    let unclassified = (&a.unclassified_values[..], &b.unclassified_values[..]);
    let mut out = documents(&old.document, &new.document, unclassified);
    let section_1 = |x: &Details| flatten("details.identification", &x.identification);
    fields(
        Product,
        section_1(a),
        section_1(b),
        Administrative,
        &mut out,
    );
    classifications(a, b, &mut out);
    fields(
        Ghs,
        without_classes(a),
        without_classes(b),
        Review,
        &mut out,
    );
    fields(Composition, components(a), components(b), Review, &mut out);
    let section_14 = |x: &Details| flatten("details.transport", &x.transport);
    fields(Transport, section_14(a), section_14(b), Review, &mut out);
    fields(
        Regulatory,
        designations(a),
        designations(b),
        Review,
        &mut out,
    );
    out.finish(&old.document, &new.document)
}
