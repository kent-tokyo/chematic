use crate::*;
use Severity::{Error, Warning};
use chematic_ghs::{Classification, Comparison, compare as compare_ghs, endpoint_key};
use chematic_resolver::{is_valid_cas, normalize_name};
use std::collections::{HashMap, HashSet};

pub(crate) fn document(d: &Document) -> ValidationReport {
    let mut r = ValidationReport {
        consistent: true,
        issues: Vec::new(),
    };
    metadata(d, &mut r);
    sections(d, &mut r);
    composition(d, &mut r);
    properties(d, &mut r);
    hazards(d, &mut r);
    regulations(d, &mut r);
    r
}

fn required(r: &mut ValidationReport, path: &str, value: &str) {
    if value.trim().is_empty() {
        r.add(Error, "required", path, "nonempty value required");
    }
}

fn metadata(d: &Document, r: &mut ValidationReport) {
    if d.schema_version != 1 {
        r.add(
            Error,
            "schema_version",
            "schema_version",
            "unsupported SDS schema",
        );
    }
    for (path, value) in [
        ("id", &d.id),
        ("revision", &d.revision),
        ("language", &d.language),
        ("jurisdiction", &d.jurisdiction),
        ("product.id", &d.product.id),
        ("product.name", &d.product.name),
        ("product.recommended_uses", &d.product.recommended_uses),
        ("supplier.name", &d.supplier.name),
        ("supplier.address", &d.supplier.address),
        ("supplier.contact", &d.supplier.contact),
        ("supplier.emergency_contact", &d.supplier.emergency_contact),
    ] {
        required(r, path, value);
    }
    if d.supersedes.as_ref().is_some_and(|day| day > &d.issued_on) {
        r.add(
            Error,
            "revision_date",
            "supersedes",
            "superseded date follows issue date",
        );
    }
    if d.product.cas.as_ref().is_some_and(|cas| !is_valid_cas(cas)) {
        r.add(
            Error,
            "invalid_cas",
            "product.cas",
            "invalid CAS syntax/check digit",
        );
    }
    for (id, s) in &d.sources {
        let p = format!("sources.{id}");
        if id.trim().is_empty()
            || [
                &s.publisher,
                &s.title,
                &s.url,
                &s.download_url,
                &s.terms_url,
                &s.attribution,
                &s.transformation,
            ]
            .iter()
            .any(|v| v.trim().is_empty())
            || s.sha256.len() != 64
            || !s.sha256.bytes().all(|b| b.is_ascii_hexdigit())
        {
            r.add(
                Error,
                "source_metadata",
                &p,
                "source metadata/hash is incomplete",
            );
        }
        if s.retrieved_on > d.issued_on {
            r.add(
                Warning,
                "later_source",
                &p,
                "source retrieval follows document issue date; review revision history",
            );
        }
    }
}

fn refs(d: &Document, r: &mut ValidationReport, path: &str, rs: &[Reference], mandatory: bool) {
    if mandatory && rs.is_empty() {
        r.add(
            Error,
            "missing_source",
            path,
            "reported facts need source references",
        );
    }
    for rf in rs {
        if !d.sources.contains_key(&rf.source_id) || rf.locator.trim().is_empty() {
            r.add(
                Error,
                "broken_reference",
                path,
                "source id must exist and locator must be nonempty",
            );
        }
    }
}

fn sections(d: &Document, r: &mut ValidationReport) {
    let expected: Vec<u8> = (1..=16).collect();
    if d.sections.iter().map(|s| s.number).collect::<Vec<_>>() != expected {
        r.add(
            Error,
            "section_sequence",
            "sections",
            "exactly sections 1 through 16 are required in order",
        );
    }
    for s in &d.sections {
        let p = format!("sections.{}", s.number);
        required(r, &p, &s.text);
        refs(
            d,
            r,
            &p,
            &s.references,
            s.state != InformationState::NotAvailable,
        );
        if s.state == InformationState::NotAvailable {
            r.add(
                Warning,
                "information_unavailable",
                &p,
                "missing information requires author review",
            );
        }
    }
}

fn concentration_valid(c: &Concentration) -> bool {
    c.min.is_finite() && c.max.is_finite() && 0.0 <= c.min && c.min <= c.max && c.max <= 100.0
}

fn composition(d: &Document, r: &mut ValidationReport) {
    let cs = &d.composition.components;
    let mut ids = HashSet::new();
    for c in cs {
        let p = format!("composition.components.{}", c.id);
        if c.id.trim().is_empty() || !ids.insert(&c.id) {
            r.add(
                Error,
                "component_id",
                &p,
                "component ids must be unique and nonempty",
            );
        }
        required(r, &p, &c.name);
        if c.cas.as_ref().is_some_and(|cas| !is_valid_cas(cas)) {
            r.add(Error, "invalid_cas", &p, "invalid CAS syntax/check digit");
        }
        if c.cas.is_none() && c.identity_note.trim().is_empty() {
            r.add(
                Warning,
                "unresolved_identity",
                &p,
                "explain missing or withheld component identity",
            );
        }
        if !concentration_valid(&c.concentration) {
            r.add(
                Error,
                "concentration_range",
                &p,
                "percent interval must be finite and within [0,100]",
            );
        }
        if c.cas.is_none() && !c.identity_note.trim().is_empty() {
            r.add(
                Warning,
                "withheld_identity",
                &p,
                "a component without a CAS number cannot be screened",
            );
        }
        refs(d, r, &p, &c.references, true);
    }
    composition_totals(d, r);
    if !d.composition.complete {
        r.add(
            Warning,
            "incomplete_composition",
            "composition",
            "unlisted material cannot be treated as nonhazardous",
        );
    }
}

fn composition_totals(d: &Document, r: &mut ValidationReport) {
    let cs = &d.composition.components;
    if cs.is_empty() {
        // An empty list cannot account for a whole product; a partial
        // disclosure may legitimately still be missing its ingredients.
        let severity = if d.composition.complete {
            Error
        } else {
            Warning
        };
        r.add(
            severity,
            "empty_composition",
            "composition.components",
            "no component is listed; the product composition cannot be checked",
        );
        return;
    }
    let same_basis = cs.first().is_some_and(|first| {
        cs.iter()
            .all(|c| c.concentration.basis == first.concentration.basis)
    });
    if !same_basis || cs.iter().any(|c| !concentration_valid(&c.concentration)) {
        r.add(
            Warning,
            "composition_basis",
            "composition",
            "invalid or mixed-basis composition cannot be summed",
        );
        return;
    }
    let low: f64 = cs.iter().map(|c| c.concentration.min).sum();
    let high: f64 = cs.iter().map(|c| c.concentration.max).sum();
    if low > 100.0 + 1e-9 || (d.composition.complete && high < 100.0 - 1e-9) {
        r.add(
            Error,
            "composition_total",
            "composition",
            "component intervals cannot account for the declared product total",
        );
    }
    if d.product.cas.is_some() && cs.len() > 1 {
        r.add(
            Warning,
            "product_cas_mixture",
            "product.cas",
            "a multi-component product CAS does not identify every ingredient",
        );
    }
}

fn properties(d: &Document, r: &mut ValidationReport) {
    for (i, v) in d.properties.iter().enumerate() {
        let p = format!("properties.{i}");
        required(r, &p, &v.name);
        if !matches!(v.section, 8..=12) {
            r.add(
                Error,
                "property_section",
                &p,
                "structured values belong to sections 8 through 12",
            );
        }
        if v.kind == ValueKind::NotAvailable {
            refs(d, r, &p, &v.references, false);
            if v.value.is_some() || v.unit.is_some() {
                r.add(
                    Error,
                    "unavailable_value",
                    &p,
                    "unavailable values cannot carry numeric/text results or units",
                );
            }
            continue;
        }
        if v.value.as_ref().is_none_or(|s| s.trim().is_empty())
            || v.unit.as_ref().is_none_or(|s| s.trim().is_empty())
        {
            r.add(
                Error,
                "property_value",
                &p,
                "reported values require a value and explicit unit (dimensionless if appropriate)",
            );
        }
        if v.method.as_ref().is_none_or(|s| s.trim().is_empty()) {
            r.add(
                Error,
                "property_method",
                &p,
                "record the measurement or calculation/prediction method",
            );
        }
        refs(d, r, &p, &v.references, true);
        if d.sections
            .iter()
            .any(|s| s.number == v.section && s.state != InformationState::Reported)
        {
            r.add(
                Error,
                "property_section_state",
                &p,
                "reported value contradicts unavailable/inapplicable section",
            );
        }
    }
}

fn subject<'a>(
    d: &'a Document,
    s: &Subject,
    r: &mut ValidationReport,
    p: &str,
) -> Option<(&'a str, Option<&'a str>)> {
    match s {
        Subject::Product => Some((&d.product.name, d.product.cas.as_deref())),
        Subject::Component { id } => match d.composition.components.iter().find(|c| &c.id == id) {
            Some(c) => Some((&c.name, c.cas.as_deref())),
            None => {
                r.add(
                    Error,
                    "unknown_subject",
                    p,
                    "referenced component does not exist",
                );
                None
            }
        },
    }
}

fn hazards(d: &Document, r: &mut ValidationReport) {
    for (i, h) in d.ghs.iter().enumerate() {
        let p = format!("ghs.{i}");
        if !d.sources.contains_key(&h.source_id) {
            r.add(
                Error,
                "broken_reference",
                &p,
                "GHS evidence source is absent",
            );
        }
        if let Err(e) = chematic_ghs::validate_record(&h.record) {
            r.add(Error, "invalid_ghs", &p, &e.to_string());
        }
        if let Some((name, cas)) = subject(d, &h.subject, r, &p) {
            let matches = cas.map_or_else(
                || {
                    h.record
                        .names
                        .iter()
                        .any(|n| normalize_name(n) == normalize_name(name))
                },
                |c| h.record.cas_numbers.iter().any(|v| v == c),
            );
            if !matches {
                r.add(
                    Error,
                    "ghs_identity",
                    &p,
                    "GHS evidence does not identify the declared subject",
                );
            }
            if h.record.cas_numbers.len() > 1 {
                r.add(
                    Warning,
                    "ghs_group",
                    &p,
                    "group evidence does not establish individual or mixture classification",
                );
            }
        }
    }
    ghs_conflicts(d, r);
    if !d.ghs.is_empty()
        && d.sections
            .iter()
            .any(|s| s.number == 2 && s.state != InformationState::Reported)
    {
        r.add(
            Error,
            "ghs_section_state",
            "sections.2",
            "GHS evidence contradicts unavailable/inapplicable hazard section",
        );
    }
    if !d.ghs.iter().any(|h| h.subject == Subject::Product) {
        r.add(
            Warning,
            "product_classification_unverified",
            "ghs",
            "ingredient evidence alone is not the product classification",
        );
    }
}

/// Compare every pair of classifications for one subject and endpoint.
fn ghs_conflicts(d: &Document, r: &mut ValidationReport) {
    let mut seen: HashMap<(&Subject, &str), Vec<&Classification>> = HashMap::new();
    for (i, h) in d.ghs.iter().enumerate() {
        for c in &h.record.classifications {
            let endpoint = endpoint_key(&c.endpoint).unwrap_or(&c.endpoint);
            let earlier = seen.entry((&h.subject, endpoint)).or_default();
            let mut found: Vec<_> = earlier
                .iter()
                .map(|old| (compare_ghs(&old.raw, &c.raw), old))
                .filter(|(result, _)| *result != Comparison::Equivalent)
                .collect();
            found.sort_by_key(|(result, _)| *result != Comparison::Different);
            if let Some((result, old)) = found.first() {
                ghs_difference(*result, old, c, &format!("ghs.{i}"), r);
            }
            earlier.push(c);
        }
    }
}

fn ghs_difference(
    result: Comparison,
    old: &Classification,
    new: &Classification,
    path: &str,
    r: &mut ValidationReport,
) {
    let (code, what) = match result {
        Comparison::Different => ("ghs_conflict", "conflicting source classifications"),
        Comparison::QualifierDiffers => (
            "ghs_qualifier_difference",
            "same categories with different qualifiers",
        ),
        _ => (
            "ghs_comparison_undetermined",
            "source classifications cannot be compared",
        ),
    };
    let edition = |c: &Classification| c.classified_in.clone().unwrap_or_else(|| "?".into());
    let message = format!(
        "{what} retained; author review required: {} ({}) / {} ({})",
        old.raw,
        edition(old),
        new.raw,
        edition(new)
    );
    r.add(Warning, code, path, &message);
}

fn regulations(d: &Document, r: &mut ValidationReport) {
    for (i, c) in d.regulations.iter().enumerate() {
        let p = format!("regulations.{i}");
        subject(d, &c.subject, r, &p);
        required(r, &p, &c.rationale);
        refs(d, r, &p, &c.references, true);
        if c.law.jurisdiction() != d.jurisdiction {
            r.add(
                Warning,
                "regulatory_jurisdiction",
                &p,
                "claim jurisdiction differs from document",
            );
        }
        if c.as_of != d.issued_on {
            r.add(
                Warning,
                "regulatory_date",
                &p,
                "claim date differs from document issue date",
            );
        }
        if matches!(
            c.status,
            chematic_regulatory::Status::Applicable | chematic_regulatory::Status::NotApplicable
        ) && !c.conditions_verified
        {
            r.add(
                Error,
                "unverified_regulatory_claim",
                &p,
                "definitive claim requires explicitly reviewed conditions",
            );
        }
        if d.sections
            .iter()
            .any(|s| s.number == 15 && s.state != InformationState::Reported)
        {
            r.add(
                Error,
                "regulatory_section_state",
                &p,
                "regulatory claim contradicts section 15 state",
            );
        }
    }
}
