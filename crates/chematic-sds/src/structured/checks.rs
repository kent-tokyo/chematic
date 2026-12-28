//! Format checks and contradictions between sections. Nothing is derived: no
//! H/P code, pictogram or classification is ever produced from another.
use super::{Details, HazardSummary, SubstanceKind, Transport};
use crate::{Document, Severity, Subject, ValidationReport, property_key};
use Severity::{Error, Warning};
use chematic_ghs::{ClassificationState, canonical, endpoint_key};
use chematic_resolver::is_inchikey;
use std::collections::{BTreeMap, BTreeSet, HashSet};

pub(super) fn details(d: &Document, x: &Details, r: &mut ValidationReport) {
    let product = product_classes(d, x);
    if let Some(h) = &x.hazard_summary {
        label_format(h, r);
        label_elements(h, &product, r);
        statements(h, &product, r);
    }
    components(d, x, r);
    flash_point(d, x, &product, r);
    unclassified(d, x, r);
    if let Some(t) = &x.transport {
        transport_format(t, r);
        transport(t, &product, r);
    }
    designations(d, x, r);
}

/// Product classification by endpoint: category tokens, empty when the source
/// says it is not classified. Unreadable or missing endpoints are absent.
type Classes = BTreeMap<&'static str, BTreeSet<String>>;

fn product_classes(d: &Document, x: &Details) -> Classes {
    let declared = x.hazard_summary.iter().flat_map(|h| {
        h.classifications
            .iter()
            .map(|c| (c.endpoint.as_str(), c.category.as_str()))
    });
    let evidence = d
        .ghs
        .iter()
        .filter(|h| h.subject == Subject::Product)
        .flat_map(|h| &h.record.classifications)
        .map(|c| (c.endpoint.as_str(), c.raw.as_str()));
    let mut classes = Classes::new();
    for (endpoint, category) in declared.chain(evidence) {
        let Some(key) = endpoint_key(endpoint) else {
            continue;
        };
        let read = canonical(category);
        match read.state {
            ClassificationState::Classified => classes
                .entry(key)
                .or_default()
                .extend(read.categories.into_iter().map(|c| c.token)),
            ClassificationState::NotClassified => {
                classes.entry(key).or_default();
            }
            _ => {}
        }
    }
    classes
}

fn code_ok(code: &str, kind: char) -> bool {
    code.split('+').all(|part| {
        let tail = part
            .strip_prefix("EUH")
            .filter(|_| kind == 'H')
            .or_else(|| part.strip_prefix(kind));
        tail.is_some_and(|t| {
            t.len() >= 3
                && t.bytes().take(3).all(|b| b.is_ascii_digit())
                && t.bytes().skip(3).all(|b| b.is_ascii_alphabetic())
        })
    })
}

fn label_format(h: &HazardSummary, r: &mut ValidationReport) {
    let pictogram = |p: &String| {
        p.strip_prefix("GHS0")
            .is_some_and(|n| n.len() == 1 && matches!(n.as_bytes()[0], b'1'..=b'9'))
    };
    if !h.pictograms.iter().all(pictogram) {
        let message = "pictograms must be GHS01 to GHS09";
        r.add(Error, "pictogram_code", "ghs.summary.pictograms", message);
    }
    let hazard = h.hazard_statements.iter().all(|c| code_ok(c, 'H'));
    let precaution = h.precautionary_statements.iter().all(|c| code_ok(c, 'P'));
    if !hazard || !precaution {
        let message = "invalid H or P code";
        r.add(Error, "statement_code", "ghs.summary.statements", message);
    }
    let words = ["危険", "警告", "Danger", "Warning"];
    if h.signal_word
        .as_deref()
        .is_some_and(|w| !words.contains(&w))
    {
        let message = "unknown signal word";
        r.add(Warning, "signal_word", "ghs.summary.signal_word", message);
    }
}

fn label_elements(h: &HazardSummary, classes: &Classes, r: &mut ValidationReport) {
    let classified = classes.values().any(|c| !c.is_empty());
    let labelled =
        !h.pictograms.is_empty() || !h.hazard_statements.is_empty() || h.signal_word.is_some();
    let path = "ghs.summary";
    if classified && !labelled {
        let message = "the product is classified but section 2 lists no label element";
        r.add(Warning, "label_elements_missing", path, message);
    }
    if !classified && labelled {
        let message = "label elements are listed without a classified endpoint";
        r.add(Warning, "label_without_classification", path, message);
    }
}

/// Endpoints under which the common hazard statements are assigned.
const STATEMENTS: [(&str, &[&str]); 26] = [
    ("H220", &["flammable_gas"]),
    ("H222", &["aerosol"]),
    ("H224", &["flammable_liquid"]),
    ("H225", &["flammable_liquid"]),
    ("H226", &["flammable_liquid"]),
    ("H227", &["flammable_liquid"]),
    ("H228", &["flammable_solid"]),
    ("H270", &["oxidizing_gas"]),
    ("H280", &["gas_under_pressure"]),
    ("H290", &["metal_corrosive"]),
    ("H300", &["acute_toxicity_oral"]),
    ("H301", &["acute_toxicity_oral"]),
    ("H302", &["acute_toxicity_oral"]),
    ("H304", &["aspiration_hazard"]),
    ("H311", &["acute_toxicity_dermal"]),
    ("H314", &["skin_corrosion_irritation"]),
    ("H315", &["skin_corrosion_irritation"]),
    ("H317", &["skin_sensitization"]),
    ("H318", &["serious_eye_damage_irritation"]),
    ("H319", &["serious_eye_damage_irritation"]),
    ("H334", &["respiratory_sensitization"]),
    ("H340", &["germ_cell_mutagenicity"]),
    ("H350", &["carcinogenicity"]),
    ("H360", &["reproductive_toxicity"]),
    ("H372", &["stot_repeated"]),
    ("H410", &["aquatic_chronic"]),
];

fn statements(h: &HazardSummary, classes: &Classes, r: &mut ValidationReport) {
    for code in h.hazard_statements.iter().flat_map(|c| c.split('+')) {
        let Some((_, endpoints)) = STATEMENTS.iter().find(|(c, _)| code.starts_with(c)) else {
            continue;
        };
        if endpoints
            .iter()
            .all(|e| classes.get(e).is_none_or(BTreeSet::is_empty))
        {
            let message = format!(
                "section 2 lists {code} but has no {} classification",
                endpoints.join("/")
            );
            let code = "statement_without_classification";
            r.add(Warning, code, "ghs.summary.hazard_statements", &message);
        }
    }
}

fn components(d: &Document, x: &Details, r: &mut ValidationReport) {
    let Some(detail) = &x.composition else { return };
    let path = "composition.details";
    if detail.kind == Some(SubstanceKind::Substance) && d.composition.components.len() > 1 {
        let message = "declared a substance but several components are listed";
        r.add(Warning, "substance_with_components", path, message);
    }
    let mut seen = HashSet::new();
    for c in &detail.components {
        if !seen.insert(&c.id) || !d.composition.components.iter().any(|k| k.id == c.id) {
            let message = "component detail must name one listed component once";
            r.add(Error, "component_id", path, message);
        }
        if c.inchikey.as_deref().is_some_and(|k| !is_inchikey(k)) {
            r.add(Error, "invalid_inchikey", path, "invalid InChIKey syntax");
        }
    }
}

/// Whether every temperature the value allows is at most `limit` °C; `None`
/// when the range straddles the limit or cannot be read.
fn at_most(value: &str, unit: &str, limit: f64) -> Option<bool> {
    let (lower, upper) = crate::quantity::celsius_bounds(value, unit)?;
    if upper <= limit {
        Some(true)
    } else if lower > limit {
        Some(false)
    } else {
        None
    }
}

fn flash_point(d: &Document, x: &Details, classes: &Classes, r: &mut ValidationReport) {
    let Some(liquid) = classes.get("flammable_liquid") else {
        return;
    };
    let classified = d.properties.iter().enumerate().filter_map(|(i, p)| {
        let (value, unit) = (p.value.as_ref()?, p.unit.as_ref()?);
        Some((format!("properties.{i}"), &p.name, value, unit))
    });
    let unclassified = x
        .unclassified_values
        .iter()
        .enumerate()
        .filter_map(|(i, p)| {
            let path = format!("properties.unclassified.{i}");
            Some((path, &p.name, &p.value, p.unit.as_ref()?))
        });
    for (path, name, value, unit) in classified.chain(unclassified) {
        if property_key(name) != Some("flash_point") {
            continue;
        }
        let expected = |limit| at_most(value, unit, limit);
        let has = |token: &str| liquid.contains(token);
        // GHS boundaries: below 23 °C is category 1 or 2, 23 to 60 is 3,
        // above 60 to 93 is 4, above 93 is not a flammable liquid.
        let contradiction = match (expected(93.0), expected(60.0)) {
            (Some(false), _) => !liquid.is_empty(),
            // Category 4 is optional in some adoptions, so "not classified"
            // is accepted here.
            (Some(true), Some(false)) => has("1") || has("2") || has("3"),
            (_, Some(true)) => liquid.is_empty() || has("4"),
            (None, _) | (_, None) => {
                let message = "flash point cannot be compared with the flammable liquid category";
                r.add(Warning, "flash_point_undetermined", &path, message);
                continue;
            }
        };
        if contradiction {
            let message = "flash point (section 9) disagrees with the flammable liquid \
                           classification (section 2)";
            r.add(Warning, "flash_point_classification", &path, message);
        }
    }
}

/// The rules of `properties` that apply to a value of unstated kind.
fn unclassified(d: &Document, x: &Details, r: &mut ValidationReport) {
    for (i, v) in x.unclassified_values.iter().enumerate() {
        let path = format!("properties.unclassified.{i}");
        if v.name.trim().is_empty() || v.value.trim().is_empty() {
            r.add(
                Error,
                "property_value",
                &path,
                "a name and a value are required",
            );
        }
        if !matches!(v.section, 8..=12) {
            let message = "structured values belong to sections 8 through 12";
            r.add(Error, "property_section", &path, message);
        }
        if v.unit.as_ref().is_none_or(|u| u.trim().is_empty()) {
            r.add(Warning, "property_unit_missing", &path, "no unit is given");
        }
        let broken = |f: &crate::Reference| {
            !d.sources.contains_key(&f.source_id) || f.locator.trim().is_empty()
        };
        if v.references.is_empty() {
            r.add(
                Error,
                "missing_source",
                &path,
                "reported facts need source references",
            );
        } else if v.references.iter().any(broken) {
            let message = "source id must exist and locator must be nonempty";
            r.add(Error, "broken_reference", &path, message);
        }
        let message = "the source does not say whether this was measured, calculated or predicted";
        r.add(Warning, "property_kind_unstated", &path, message);
    }
}

fn transport_format(t: &Transport, r: &mut ValidationReport) {
    let digits = |n: &String| n.len() == 4 && n.bytes().all(|b| b.is_ascii_digit());
    if t.un_number.as_ref().is_some_and(|n| !digits(n)) {
        r.add(
            Error,
            "un_number",
            "ghs.transport",
            "UN number must be four digits",
        );
    }
    if t.packing_group
        .as_deref()
        .is_some_and(|g| !matches!(g, "I" | "II" | "III"))
    {
        let message = "packing group must be I, II or III";
        r.add(Error, "packing_group", "ghs.transport", message);
    }
    if t.regulated == Some(false) && (t.un_number.is_some() || t.hazard_class.is_some()) {
        let message = "marked not regulated but a UN number or class is given";
        r.add(Warning, "transport_contradiction", "ghs.transport", message);
    }
}

/// Transport class, the GHS endpoint it corresponds to, and the categories
/// that fall in the class.
const CLASSES: [(&str, &str, &[&str]); 6] = [
    ("3", "flammable_liquid", &["1", "2", "3"]),
    ("4.1", "flammable_solid", &["1", "2"]),
    ("4.3", "water_reactive", &["1", "2", "3"]),
    ("5.1", "oxidizing_liquid", &["1", "2", "3"]),
    ("5.1", "oxidizing_solid", &["1", "2", "3"]),
    (
        "5.2",
        "organic_peroxide",
        &["type A", "type B", "type C", "type D", "type E", "type F"],
    ),
];

fn transport(t: &Transport, classes: &Classes, r: &mut ValidationReport) {
    let listed: Vec<&str> = t
        .hazard_class
        .iter()
        .chain(&t.subsidiary_classes)
        .map(String::as_str)
        .collect();
    let stated = t.regulated == Some(false) || t.hazard_class.is_some();
    for (class, endpoint, categories) in CLASSES {
        let Some(found) = classes.get(endpoint) else {
            continue;
        };
        let inside = categories.iter().any(|c| found.contains(*c));
        if inside && stated && !listed.contains(&class) {
            let message = format!("classified as {endpoint} but transport class {class} is absent");
            r.add(
                Warning,
                "transport_class_missing",
                "ghs.transport",
                &message,
            );
        }
        if found.is_empty() && listed.contains(&class) && class != "5.1" {
            let message = format!("transport class {class} but not classified as {endpoint}");
            r.add(
                Warning,
                "transport_class_unsupported",
                "ghs.transport",
                &message,
            );
        }
    }
}

fn designations(d: &Document, x: &Details, r: &mut ValidationReport) {
    for (i, s) in x.designations.iter().enumerate() {
        let path = format!("regulations.designations.{i}");
        if s.designation.trim().is_empty() {
            r.add(Error, "required", &path, "nonempty designation required");
        }
        if let Some(id) = &s.component_id
            && !d.composition.components.iter().any(|c| &c.id == id)
        {
            let message = "section 15 names a component that section 3 does not list";
            r.add(Error, "unknown_subject", &path, message);
        }
        if s.law.jurisdiction() != d.jurisdiction {
            let message = "designation jurisdiction differs from document";
            r.add(Warning, "regulatory_jurisdiction", &path, message);
        }
    }
}
