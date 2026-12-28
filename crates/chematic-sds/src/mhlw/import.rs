use super::json::{count, leaves, parse, string, strings, take};
use super::*;
use crate::{
    Basis, Component, ComponentDetail, Composition, CompositionDetail, Concentration,
    DeclaredClass, Designation, Details, Document, HazardSummary, Identification, InformationState,
    Product, Property, Reference, Section, SubstanceKind, Supplier, Transport, ValueKind,
};
use chematic_regulatory::registry::Law;
use chematic_resolver::{is_inchikey, is_valid_cas};
use serde_json::{Value, value::RawValue};
use std::collections::{BTreeMap, BTreeSet};

/// What the reader has collected besides the document.
struct Reader {
    tree: Value,
    sourced: bool,
    assumed: Vec<MhlwItem>,
}

impl Reader {
    fn string(&mut self, path: &str) -> Option<String> {
        string(&mut self.tree, path)
    }

    fn assume(&mut self, path: &str, value: &str) {
        self.assumed.push(MhlwItem {
            path: path.replace('/', "."),
            value: value.into(),
        });
    }

    fn references(&self, locator: &str) -> Vec<Reference> {
        let reference = || Reference {
            source_id: SOURCE.into(),
            locator: locator.replace('/', "."),
        };
        self.sourced.then(reference).into_iter().collect()
    }
}

/// Read exchange-format JSON. `source` says where the data came from; without
/// it, validation reports that the facts have no source.
pub fn from_mhlw(json: &str, source: Option<Source>) -> Result<MhlwImport, Error> {
    let (tree, raw) = parse(json)?;
    let mut r = Reader {
        tree,
        sourced: source.is_some(),
        assumed: Vec::new(),
    };
    let sections = sections(&r, &raw)?;
    let issued_on = r
        .string("Datasheet/IssueDate")
        .ok_or_else(|| Error("Datasheet.IssueDate is required and is not filled in".into()))?
        .parse()?;
    let mut revisions = strings(&mut r.tree, "Datasheet/VersionNo");
    let mut details = Details::default();
    let mut head = identification(&mut r, &mut details);
    head.revision = revisions.pop().unwrap_or_default();
    let composition = composition(&mut r, &mut details);
    details.hazard_summary = hazard(&mut r);
    let properties = properties(&mut r);
    details.transport = transport(&mut r);
    details.designations = designations(&mut r, &composition);
    let mut text_only = Vec::new();
    leaves(&r.tree, "", &mut text_only);
    let document = Document {
        schema_version: 1,
        id: head.id,
        revision: head.revision,
        issued_on,
        supersedes: None,
        language: "ja".into(),
        jurisdiction: "JP".into(),
        product: head.product,
        supplier: head.supplier,
        composition,
        sections,
        properties,
        ghs: Vec::new(),
        regulations: Vec::new(),
        sources: source
            .into_iter()
            .map(|s| (SOURCE.to_string(), s))
            .collect(),
    };
    Ok(MhlwImport {
        document: StructuredDocument::new(document, details),
        text_only,
        assumed: r.assumed,
    })
}

/// Each section keeps its members as written.
fn sections(r: &Reader, raw: &BTreeMap<String, Box<RawValue>>) -> Result<Vec<Section>, Error> {
    let mut sections = Vec::new();
    for (i, key) in SECTIONS.iter().enumerate() {
        let number = i as u8 + 1;
        let members: Vec<String> = raw
            .iter()
            .filter(|(k, _)| {
                k.as_str() == *key || (number == 16 && !SECTIONS.contains(&k.as_str()))
            })
            .map(|(k, v)| Ok(format!("{}:{}", serde_json::to_string(k)?, v.get())))
            .collect::<Result<_, serde_json::Error>>()
            .map_err(super::json::fail)?;
        let supplied = !members.is_empty();
        sections.push(Section {
            number,
            state: if supplied {
                InformationState::Reported
            } else {
                InformationState::NotAvailable
            },
            text: if supplied {
                format!("{{{}}}", members.join(","))
            } else {
                "Not supplied in the MHLW data.".into()
            },
            references: if supplied {
                r.references(key)
            } else {
                Vec::new()
            },
        });
    }
    Ok(sections)
}

struct Head {
    id: String,
    revision: String,
    product: Product,
    supplier: Supplier,
}

fn identification(r: &mut Reader, details: &mut Details) -> Head {
    let at = |name: &str| format!("Identification/{name}");
    let name = r
        .string(&at("TradeProductIdentity/TradeNameJP"))
        .or_else(|| r.string(&at("TradeProductIdentity/TradeNameEN")))
        .unwrap_or_default();
    let codes = strings(&mut r.tree, &at("TradeProductIdentity/ProductNoUser"));
    let numbers = strings(&mut r.tree, &at("SpecificationNo"));
    let telephone = r.string(&at("SupplierInformation/Phone"));
    let email = r.string(&at("SupplierInformation/Email"));
    let emergency = r
        .string(&at("SupplierInformation/EmergencyContact/0/Phone"))
        .unwrap_or_default();
    let supplier = Supplier {
        name: r
            .string(&at("SupplierInformation/CompanyName"))
            .unwrap_or_default(),
        address: r
            .string(&at("SupplierInformation/Address"))
            .unwrap_or_default(),
        contact: telephone
            .clone()
            .or_else(|| email.clone())
            .unwrap_or_default(),
        emergency_contact: emergency,
    };
    let uses = strings(&mut r.tree, &at("UseAndUseAdvisedAgainst/Use"));
    let code = codes.first().cloned();
    if code.is_some() || telephone.is_some() || email.is_some() {
        details.identification = Some(Identification {
            product_code: code.clone(),
            telephone,
            email,
        });
    }
    let code = code.unwrap_or_default();
    Head {
        id: numbers.first().cloned().unwrap_or_else(|| code.clone()),
        revision: String::new(),
        product: Product {
            id: code,
            name,
            cas: None,
            recommended_uses: uses.join("; "),
        },
        supplier,
    }
}

fn composition(r: &mut Reader, details: &mut Details) -> Composition {
    let kind = match r
        .tree
        .pointer("/Composition/CompositionType")
        .and_then(Value::as_str)
    {
        Some("化学物質") => Some(SubstanceKind::Substance),
        Some("混合物") => Some(SubstanceKind::Mixture),
        _ => None,
    };
    if kind.is_some() {
        take(&mut r.tree, "Composition/CompositionType");
    }
    let list = "Composition/CompositionAndConcentration";
    let mut components = Vec::new();
    let mut extra = Vec::new();
    for i in 0..count(&r.tree, list) {
        let (component, detail) = component(r, &format!("{list}/{i}"), format!("c{}", i + 1));
        components.push(component);
        if detail
            != (ComponentDetail {
                id: detail.id.clone(),
                ..Default::default()
            })
        {
            extra.push(detail);
        }
    }
    if kind.is_some() || !extra.is_empty() {
        details.composition = Some(CompositionDetail {
            kind,
            components: extra,
        });
    }
    // The format carries no statement that the list is complete.
    Composition {
        complete: false,
        components,
    }
}

fn component(r: &mut Reader, at: &str, id: String) -> (Component, ComponentDetail) {
    let substance = format!("{at}/SubstanceIdentifiers");
    let names = [
        "SubstanceNames/GenericName",
        "SubstanceNames/IupacName",
        "SubstanceNames/CasInventoryName",
    ];
    let name = names
        .iter()
        .find_map(|n| r.string(&format!("{substance}/{n}")))
        .or_else(|| r.string(&format!("{substance}/CommonName/OtherName/0")))
        .unwrap_or_default();
    let (cas, identity_note) = identity(r, &substance);
    let inchikey = r
        .tree
        .pointer(&format!("/{at}/InChIKey"))
        .and_then(Value::as_str)
        .is_some_and(is_inchikey)
        .then(|| r.string(&format!("{at}/InChIKey")))
        .flatten();
    let gazette = format!("{at}/gazetteNo/CSCL/CsclGazetteNo");
    let gazette_number = (count(&r.tree, &gazette) == 1)
        .then(|| strings(&mut r.tree, &gazette).pop())
        .flatten();
    let detail = ComponentDetail {
        id: id.clone(),
        ec_number: ec_number(r, &substance),
        gazette_number,
        smiles: r.string(&format!("{at}/SMILES")),
        inchikey,
        undisclosed_reason: None,
    };
    let component = Component {
        id,
        name,
        cas,
        identity_note,
        concentration: concentration(r, &format!("{at}/Concentration")),
        references: r.references(at),
    };
    (component, detail)
}

/// A single well-formed CAS number, otherwise the source wording as a note.
fn identity(r: &mut Reader, substance: &str) -> (Option<String>, String) {
    let path = format!("{substance}/SubstanceIdentity/CASno/FullText");
    let mut listed = strings(&mut r.tree, &path);
    let secret = r
        .tree
        .pointer(&format!("/{substance}/CBI"))
        .and_then(Value::as_bool)
        == Some(true);
    if secret {
        take(&mut r.tree, &format!("{substance}/CBI"));
    }
    let shaped = |s: &String| {
        is_valid_cas(s)
            || (s.split('-').count() == 3 && s.bytes().all(|b| b.is_ascii_digit() || b == b'-'))
    };
    if listed.len() == 1 && shaped(&listed[0]) {
        return (listed.pop(), String::new());
    }
    if secret {
        listed.push("営業秘密 (CBI)".into());
    }
    (None, listed.join("; "))
}

fn ec_number(r: &mut Reader, substance: &str) -> Option<String> {
    let path = format!("{substance}/SubstanceIdentity/OtherNo");
    let index = (0..count(&r.tree, &path)).find(|i| {
        let name = format!("/{path}/{i}/IdentityName");
        r.tree.pointer(&name).and_then(Value::as_str) == Some("EC番号")
    })?;
    let number = r.string(&format!("{path}/{index}/FullText"))?;
    take(&mut r.tree, &format!("{path}/{index}/IdentityName"));
    Some(number)
}

/// Symbol and number of one side of a numeric range.
fn side<'a>(range: &'a Value, name: &str) -> Option<(&'a str, f64)> {
    let side = range.get(name)?;
    Some((
        side.get("ValueSymbol")
            .and_then(Value::as_str)
            .unwrap_or(""),
        side.get("Value")?.as_f64()?,
    ))
}

/// The closed percent interval a range allows. Anything not fully understood
/// stays 0 to 100, which asserts nothing, and keeps its source items.
fn concentration(r: &mut Reader, at: &str) -> Concentration {
    let path = format!("{at}/NumericRangeWithUnitAndQualifier");
    let unknown = Concentration {
        min: 0.0,
        max: 100.0,
        basis: Basis::MassPercent,
    };
    let Some(range) = r.tree.pointer(&format!("/{path}")) else {
        r.assume(at, "no concentration is given; recorded as 0 to 100");
        return unknown;
    };
    let unit = range.get("Unit").and_then(Value::as_str);
    let basis = match unit {
        Some("Weight-%" | "%") => Some(Basis::MassPercent),
        Some("Vol-%") => Some(Basis::VolumePercent),
        Some("mol-%") => Some(Basis::MolePercent),
        _ => None,
    };
    let exact = side(range, "ExactValue");
    let lower = side(range, "LowerValue");
    let upper = side(range, "UpperValue");
    let bounds = match (exact, lower, upper) {
        (Some(("eq" | "", v)), None, None) => Some((v, v)),
        (None, low, high) if low.is_some() || high.is_some() => {
            Some((low.map_or(0.0, |s| s.1), high.map_or(100.0, |s| s.1)))
        }
        _ => None,
    };
    let usable = |v: f64| (0.0..=100.0).contains(&v) && crate::concentration::decimal(v).is_ok();
    let exclusive = [lower, upper]
        .into_iter()
        .flatten()
        .any(|(s, _)| matches!(s, "gt" | "lt"));
    let percent = unit == Some("%");
    match (basis, bounds) {
        (Some(basis), Some((min, max))) if usable(min) && usable(max) && min <= max => {
            take(&mut r.tree, &path);
            if percent {
                r.assume(at, "unit % read as mass percent");
            }
            if exclusive {
                r.assume(at, "exclusive bound recorded as inclusive");
            }
            Concentration { min, max, basis }
        }
        _ => {
            r.assume(at, "concentration not readable; recorded as 0 to 100");
            unknown
        }
    }
}

fn classification(endpoint: &str, category: String) -> DeclaredClass {
    DeclaredClass {
        endpoint: endpoint.into(),
        category,
    }
}

fn hazard(r: &mut Reader) -> Option<HazardSummary> {
    let base = "HazardIdentification";
    let mut h = HazardSummary::default();
    for (member, _, name) in ENDPOINTS {
        if let Some(category) = r.string(&format!("{base}/Classification/{member}")) {
            h.classifications.push(classification(name, category));
        }
    }
    for (member, _, name) in ORGANS {
        let list = format!("{base}/Classification/HealthEffect/{member}");
        for i in 0..count(&r.tree, &list) {
            if let Some(category) = r.string(&format!("{list}/{i}/Category")) {
                h.classifications.push(classification(name, category));
            }
        }
    }
    label(r, &mut h);
    (h != HazardSummary::default()).then_some(h)
}

fn label(r: &mut Reader, h: &mut HazardSummary) {
    let base = "HazardIdentification/HazardLabelling";
    let names = strings(&mut r.tree, &format!("{base}/HazardPictogram"));
    for name in names {
        match PICTOGRAMS.iter().position(|p| *p == name) {
            Some(i) => h.pictograms.push(format!("GHS0{}", i + 1)),
            // Kept as written so that validation reports it.
            None => h.pictograms.push(name),
        }
    }
    h.signal_word = r.string(&format!("{base}/SignalWord"));
    let list = format!("{base}/HazardStatement");
    for i in 0..count(&r.tree, &list) {
        h.hazard_statements
            .extend(r.string(&format!("{list}/{i}/HazardStatementCode")));
    }
    for group in STATEMENT_GROUPS {
        let list = format!("{base}/PrecautionaryStatements/{group}");
        for i in 0..count(&r.tree, &list) {
            let code = format!("{list}/{i}/PrecautionaryStatementCode");
            h.precautionary_statements.extend(r.string(&code));
        }
    }
    h.other_hazards = r.string("HazardIdentification/OtherHazardsInfo/FullText");
}

/// A numeric range in the notation the value comparison reads.
fn written(range: &Value) -> Option<String> {
    let number = |name: &str| {
        let side = range.get(name)?;
        let symbol = side
            .get("ValueSymbol")
            .and_then(Value::as_str)
            .unwrap_or("");
        Some((symbol, side.get("Value")?.as_number()?.to_string()))
    };
    if let Some((symbol, v)) = number("ExactValue") {
        return Some(match symbol {
            "ca" => format!("約{v}"),
            _ => v,
        });
    }
    let lower = number("LowerValue").map(|(s, v)| (s == "gt", v));
    let upper = number("UpperValue").map(|(s, v)| (s == "lt", v));
    let low = |(strict, v): &(bool, String)| format!("{}{v}", if *strict { ">" } else { ">=" });
    let high = |(strict, v): &(bool, String)| format!("{}{v}", if *strict { "<" } else { "<=" });
    match (lower, upper) {
        (Some((false, l)), Some((false, u))) => Some(format!("{l}〜{u}")),
        (Some(l), Some(u)) => Some(format!("{}, {}", low(&l), high(&u))),
        (Some(l), None) => Some(low(&l)),
        (None, Some(u)) => Some(high(&u)),
        (None, None) => None,
    }
}

fn properties(r: &mut Reader) -> Vec<Property> {
    let mut out = Vec::new();
    for (member, name) in PROPERTIES {
        let list = format!("PhysicalChemicalProperties/{member}");
        for i in 0..count(&r.tree, &list) {
            out.extend(property(r, &format!("{list}/{i}"), name));
        }
    }
    out
}

fn property(r: &mut Reader, at: &str, default_name: &str) -> Option<Property> {
    let path = format!("{at}/NumericRangeWithUnitAndQualifier");
    let range = r.tree.pointer(&format!("/{path}"))?;
    let value = written(range)?;
    take(&mut r.tree, &format!("{path}/ExactValue"));
    take(&mut r.tree, &format!("{path}/LowerValue"));
    take(&mut r.tree, &format!("{path}/UpperValue"));
    let name = r.string(&format!("{at}/ItemName"));
    let name = name.unwrap_or_else(|| default_name.into());
    let unit = r
        .string(&format!("{path}/Unit"))
        // pH has no unit.
        .or_else(|| (default_name == "pH").then(|| "-".into()));
    let conditions = r.string(&format!("{at}/Condition")).unwrap_or_default();
    r.assume(at, "the format does not say whether the value was measured");
    Some(Property {
        section: 9,
        name,
        kind: ValueKind::Measured,
        value: Some(value),
        unit,
        conditions,
        method: r.string(&format!("{at}/Method")),
        references: r.references(at),
    })
}

/// The one value a field has across all transport entries. Differing values
/// stay in the source only.
fn agreed(r: &mut Reader, entries: &[String], field: &str) -> Option<String> {
    let paths: Vec<String> = entries.iter().map(|e| format!("{e}/{field}")).collect();
    let values: BTreeSet<&str> = paths
        .iter()
        .filter_map(|p| r.tree.pointer(&format!("/{p}"))?.as_str())
        .filter(|v| !v.trim().is_empty())
        .collect();
    let [value] = values.into_iter().collect::<Vec<_>>()[..] else {
        return None;
    };
    let value = value.to_string();
    for path in paths {
        r.string(&path);
    }
    Some(value)
}

fn transport(r: &mut Reader) -> Option<Transport> {
    let list = "TransportInformation/InternationalRegulations";
    let entries: Vec<String> = (0..count(&r.tree, list))
        .flat_map(|i| {
            let names = format!("{list}/{i}/RegulationName");
            (0..count(&r.tree, &names)).map(move |j| format!("{names}/{j}"))
        })
        .collect();
    let mut t = Transport {
        un_number: agreed(r, &entries, "UnNo").map(|n| n.trim_start_matches("UN").trim().into()),
        proper_shipping_name: agreed(r, &entries, "ProperShippingName"),
        hazard_class: agreed(r, &entries, "DangerReleasingSubstance"),
        subsidiary_classes: agreed(r, &entries, "SubsidiaryRisk").into_iter().collect(),
        packing_group: agreed(r, &entries, "PackingGroup"),
        ..Transport::default()
    };
    let marine: Vec<String> = (0..count(&r.tree, list))
        .map(|i| format!("{list}/{i}"))
        .collect();
    let flags: BTreeSet<Option<bool>> = marine
        .iter()
        .filter_map(|e| r.tree.pointer(&format!("/{e}/MarinePollutant"))?.as_str())
        .map(|v| match v {
            "該当" => Some(true),
            "非該当" => Some(false),
            _ => None,
        })
        .collect();
    if let [Some(flag)] = flags.into_iter().collect::<Vec<_>>()[..] {
        t.marine_pollutant = Some(flag);
        for entry in marine {
            take(&mut r.tree, &format!("{entry}/MarinePollutant"));
        }
    }
    t.regulated = t.un_number.is_some().then_some(true);
    (t != Transport::default()).then_some(t)
}

fn designations(r: &mut Reader, composition: &Composition) -> Vec<Designation> {
    let base = "RegulatoryInformation";
    let mut lists = vec![
        (Law::JpPrtr, format!("{base}/PRTRLaw/Composition")),
        (Law::JpPdscl, format!("{base}/PDSCA/Composition")),
    ];
    let ishl = format!("{base}/ISHA/ISHAregulation");
    lists.extend(
        (0..count(&r.tree, &ishl)).map(|i| (Law::JpIshl, format!("{ishl}/{i}/Composition"))),
    );
    let mut out = Vec::new();
    for (law, list) in lists {
        for i in 0..count(&r.tree, &list) {
            out.extend(designation(r, law, &format!("{list}/{i}"), composition));
        }
    }
    out
}

/// A statement is taken over only when it names a listed component by CAS.
fn designation(
    r: &mut Reader,
    law: Law,
    at: &str,
    composition: &Composition,
) -> Option<Designation> {
    let cas = format!("/{at}/SubstanceIdentifiers/SubstanceIdentity/CASno/FullText/0");
    let cas = r.tree.pointer(&cas)?.as_str()?;
    let component = composition
        .components
        .iter()
        .find(|c| c.cas.as_deref() == Some(cas))?;
    let listed = r.tree.pointer(&format!("/{at}/isApplicable"))?.as_bool()?;
    let designation = r.string(&format!("{at}/Classification"))?;
    take(&mut r.tree, &format!("{at}/isApplicable"));
    Some(Designation {
        law,
        component_id: Some(component.id.clone()),
        designation,
        management_number: r.string(&format!("{at}/JPSNo")),
        listed,
    })
}
