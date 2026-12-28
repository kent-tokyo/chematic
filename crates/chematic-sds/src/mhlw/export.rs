use super::json::fail;
use super::*;
use crate::{InformationState, SubstanceKind};
use chematic_ghs::endpoint_key;
use chematic_regulatory::registry::Law;
use serde_json::{Map, Value, json, value::RawValue};
use std::collections::BTreeMap;

/// Write a document in the exchange format. A section whose text is the source
/// JSON of an import is copied as is; otherwise the section is built from the
/// structured data and its text is kept under `AdditionalInfo`.
pub fn to_mhlw(document: &StructuredDocument) -> Result<MhlwExport, Error> {
    let mut members: BTreeMap<String, String> = BTreeMap::new();
    let mut built = build(document);
    for section in &document.document.sections {
        let Some(&key) = usize::from(section.number)
            .checked_sub(1)
            .and_then(|i| SECTIONS.get(i))
        else {
            continue;
        };
        match source_members(&section.text, section.number) {
            Some(source) => {
                built.remove(key);
                if section.number == 16 {
                    built.remove("Datasheet");
                }
                members.extend(source.into_iter().map(|(k, v)| (k, v.get().to_string())));
            }
            None if section.state != InformationState::NotAvailable => {
                let note = json!([{"ItemName": "本文", "FullText": [section.text]}]);
                let entry = built.entry(key.into()).or_insert_with(|| json!({}));
                // These two sections are lists in the format.
                match entry {
                    Value::Array(a) => a.push(json!({"AdditionalInfo": note})),
                    Value::Object(o) if matches!(section.number, 11 | 12) && o.is_empty() => {
                        *entry = json!([{"AdditionalInfo": note}]);
                    }
                    other => other["AdditionalInfo"] = note,
                }
            }
            None => {}
        }
    }
    for (key, mut value) in built {
        prune(&mut value);
        if !empty(&value) {
            members.entry(key).or_insert_with(|| value.to_string());
        }
    }
    let body: Vec<String> = members
        .iter()
        .map(|(k, v)| Ok(format!("{}:{v}", serde_json::to_string(k)?)))
        .collect::<Result<_, serde_json::Error>>()
        .map_err(fail)?;
    let json = format!("{{{}}}", body.join(","));
    let not_written = losses(document, &json)?;
    Ok(MhlwExport { json, not_written })
}

/// The members of an imported section, if its text is one.
fn source_members(text: &str, number: u8) -> Option<BTreeMap<String, Box<RawValue>>> {
    let members: BTreeMap<String, Box<RawValue>> = serde_json::from_str(text).ok()?;
    let own = SECTIONS[usize::from(number) - 1];
    let belongs = |k: &String| k == own || (number == 16 && !SECTIONS.contains(&k.as_str()));
    (!members.is_empty() && members.keys().all(belongs)).then_some(members)
}

fn empty(v: &Value) -> bool {
    match v {
        Value::Null => true,
        Value::String(s) => s.is_empty(),
        Value::Array(a) => a.is_empty(),
        Value::Object(o) => o.is_empty(),
        _ => false,
    }
}

/// The format asks for absent items to be left out, not written empty.
fn prune(v: &mut Value) {
    match v {
        Value::Object(o) => {
            o.values_mut().for_each(prune);
            o.retain(|_, v| !empty(v));
        }
        Value::Array(a) => {
            a.iter_mut().for_each(prune);
            a.retain(|v| !empty(v));
        }
        _ => {}
    }
}

fn build(x: &StructuredDocument) -> BTreeMap<String, Value> {
    let d = &x.document;
    BTreeMap::from([
        (
            "Datasheet".into(),
            json!({"IssueDate": d.issued_on, "VersionNo": [d.revision],
                   "SDS-SchemaVersionNo": "1.0"}),
        ),
        ("Identification".into(), identification(x)),
        ("HazardIdentification".into(), hazard(x)),
        ("Composition".into(), composition(x)),
        ("PhysicalChemicalProperties".into(), properties(x)),
        ("TransportInformation".into(), transport(x)),
        ("RegulatoryInformation".into(), regulatory(x)),
    ])
}

fn identification(x: &StructuredDocument) -> Value {
    let d = &x.document;
    let details = x.details.identification.clone().unwrap_or_default();
    let (mut phone, mut email) = (details.telephone, details.email);
    if phone.is_none() && email.is_none() {
        let contact = Some(d.supplier.contact.clone());
        if d.supplier.contact.contains('@') {
            email = contact;
        } else {
            phone = contact;
        }
    }
    let name = if d.language.starts_with("ja") {
        "TradeNameJP"
    } else {
        "TradeNameEN"
    };
    let code = details.product_code.unwrap_or_else(|| d.product.id.clone());
    let mut identity = json!({"ProductNoUser": [code]});
    identity[name] = json!(d.product.name);
    json!({
        "TradeProductIdentity": identity,
        "SpecificationNo": [d.id],
        "SupplierInformation": {
            "CompanyName": d.supplier.name,
            "Address": d.supplier.address,
            "Phone": phone,
            "Email": email,
            "EmergencyContact": [{"Phone": d.supplier.emergency_contact}],
        },
        "UseAndUseAdvisedAgainst": {"Use": [d.product.recommended_uses]},
    })
}

fn set(root: &mut Value, path: &str, value: Value) {
    let mut node = root;
    for key in path.split('/') {
        node = &mut node[key];
    }
    *node = value;
}

fn hazard(x: &StructuredDocument) -> Value {
    let Some(h) = &x.details.hazard_summary else {
        return json!({});
    };
    let mut out = json!({});
    let mut organs: BTreeMap<&str, Vec<Value>> = BTreeMap::new();
    for class in &h.classifications {
        let Some(key) = endpoint_key(&class.endpoint) else {
            continue;
        };
        if let Some((member, ..)) = ORGANS.iter().find(|(_, k, _)| *k == key) {
            let entry = json!({"Category": class.category});
            organs.entry(member).or_default().push(entry);
        } else if let Some((member, ..)) = ENDPOINTS.iter().find(|(_, k, _)| *k == key) {
            set(
                &mut out,
                &format!("Classification/{member}"),
                json!(class.category),
            );
        }
    }
    for (member, entries) in organs {
        let path = format!("Classification/HealthEffect/{member}");
        set(&mut out, &path, json!(entries));
    }
    let pictograms: Vec<&str> = h
        .pictograms
        .iter()
        .filter_map(|p| {
            let n: usize = p.strip_prefix("GHS0")?.parse().ok()?;
            PICTOGRAMS.get(n.checked_sub(1)?).copied()
        })
        .collect();
    let statements: Vec<Value> = h
        .hazard_statements
        .iter()
        .map(|c| json!({"HazardStatementCode": c}))
        .collect();
    let mut label = json!({"HazardPictogram": pictograms, "SignalWord": h.signal_word,
                           "HazardStatement": statements});
    for (digit, group) in ['2', '3', '4', '5'].into_iter().zip(STATEMENT_GROUPS) {
        // P2xx prevention, P3xx response, P4xx storage, P5xx disposal.
        let codes: Vec<Value> = h
            .precautionary_statements
            .iter()
            .filter(|c| c.chars().nth(1) == Some(digit))
            .map(|c| json!({"PrecautionaryStatementCode": c}))
            .collect();
        label["PrecautionaryStatements"][group] = json!(codes);
    }
    out["HazardLabelling"] = label;
    out["OtherHazardsInfo"] = json!({"FullText": h.other_hazards});
    out
}

fn substance(x: &StructuredDocument, component: &crate::Component) -> Value {
    let note = (!component.identity_note.is_empty()).then(|| component.identity_note.clone());
    let cas = component.cas.clone().or(note);
    let ec = x.details.composition.as_ref().and_then(|c| {
        let detail = c.components.iter().find(|k| k.id == component.id)?;
        detail.ec_number.clone()
    });
    let other: Vec<Value> = ec
        .into_iter()
        .map(|n| json!({"IdentityName": "EC番号", "FullText": n}))
        .collect();
    json!({
        "SubstanceNames": {"GenericName": component.name},
        "SubstanceIdentity": {"CASno": {"FullText": [cas]}, "OtherNo": other},
    })
}

fn composition(x: &StructuredDocument) -> Value {
    let details = x.details.composition.clone().unwrap_or_default();
    let components: Vec<Value> = x
        .document
        .composition
        .components
        .iter()
        .map(|c| {
            let extra = details.components.iter().find(|k| k.id == c.id);
            let unit = match c.concentration.basis {
                crate::Basis::MassPercent => "Weight-%",
                crate::Basis::VolumePercent => "Vol-%",
                crate::Basis::MolePercent => "mol-%",
            };
            let (min, max) = (c.concentration.min, c.concentration.max);
            let range = if min == max {
                json!({"ExactValue": {"ValueSymbol": "eq", "Value": min}, "Unit": unit})
            } else {
                json!({"LowerValue": {"ValueSymbol": "ge", "Value": min},
                       "UpperValue": {"ValueSymbol": "le", "Value": max}, "Unit": unit})
            };
            let gazette: Vec<&String> = extra
                .and_then(|e| e.gazette_number.as_ref())
                .into_iter()
                .collect();
            json!({
                "SubstanceIdentifiers": substance(x, c),
                "SMILES": extra.and_then(|e| e.smiles.as_ref()),
                "InChIKey": extra.and_then(|e| e.inchikey.as_ref()),
                "gazetteNo": {"CSCL": {"CsclGazetteNo": gazette}},
                "Concentration": {"NumericRangeWithUnitAndQualifier": range},
            })
        })
        .collect();
    let kind = details.kind.map(|k| match k {
        SubstanceKind::Substance => "化学物質",
        SubstanceKind::Mixture => "混合物",
    });
    json!({"CompositionType": kind, "CompositionAndConcentration": components})
}

/// A plain number, `a〜b` or a one-sided bound as a numeric range.
fn range(value: &str, unit: Option<&String>) -> Option<Value> {
    let number = |t: &str| t.trim().parse::<f64>().ok().filter(|n| n.is_finite());
    let side = |symbol: &str, v: f64| json!({"ValueSymbol": symbol, "Value": v});
    let mut out = json!({"Unit": unit.filter(|u| *u != "-")});
    let bounds = [
        (">=", "LowerValue", "ge"),
        ("<=", "UpperValue", "le"),
        (">", "LowerValue", "gt"),
        ("<", "UpperValue", "lt"),
    ];
    if let Some(v) = number(value) {
        out["ExactValue"] = side("eq", v);
    } else if let Some(v) = value.strip_prefix('約').and_then(number) {
        out["ExactValue"] = side("ca", v);
    } else if let Some((low, high)) = value.split_once('〜') {
        out["LowerValue"] = side("ge", number(low)?);
        out["UpperValue"] = side("le", number(high)?);
    } else {
        let (name, symbol, v) = bounds.iter().find_map(|(mark, name, symbol)| {
            Some((name, symbol, number(value.strip_prefix(mark)?)?))
        })?;
        out[*name] = side(symbol, v);
    }
    Some(out)
}

fn properties(x: &StructuredDocument) -> Value {
    let mut groups: BTreeMap<&str, Vec<Value>> = BTreeMap::new();
    let classified = x.document.properties.iter().filter_map(|p| {
        let value = p.value.as_deref()?;
        Some((&p.name, value, p.unit.as_ref(), &p.conditions, &p.method))
    });
    let unclassified = x.details.unclassified_values.iter().map(|p| {
        let unit = p.unit.as_ref();
        (&p.name, p.value.as_str(), unit, &p.conditions, &p.method)
    });
    for (property_name, value, unit, conditions, method) in classified.chain(unclassified) {
        let key = crate::property_key(property_name);
        let Some((member, _)) = PROPERTIES.iter().find(|(_, name)| {
            name == property_name || (key.is_some() && crate::property_key(name) == key)
        }) else {
            continue;
        };
        let Some(range) = range(value, unit) else {
            continue;
        };
        let item = [
            "MeltingPointRelated",
            "BoilingPointRelated",
            "ExplosionLimit",
            "DynamicViscosity",
            "Densities",
        ]
        .contains(member)
        .then_some(property_name);
        // These members take a structured condition, the others text.
        let condition = (!matches!(
            *member,
            "PhValue"
                | "DynamicViscosity"
                | "VapourPressure"
                | "PartitionCoefficient"
                | "Solubilities/WaterSolubility"
                | "MeltingPointRelated"
                | "BoilingPointRelated"
        ))
        .then_some(conditions);
        groups.entry(member).or_default().push(json!({
            "ItemName": item,
            "NumericRangeWithUnitAndQualifier": range,
            "Method": method,
            "Condition": condition,
        }));
    }
    let mut out = json!({});
    for (member, entries) in groups {
        set(&mut out, member, json!(entries));
    }
    out
}

fn transport(x: &StructuredDocument) -> Value {
    let Some(t) = &x.details.transport else {
        return json!({});
    };
    let un = t.un_number.as_ref().map(|n| format!("UN{n}"));
    let marine = t
        .marine_pollutant
        .map(|m| if m { "該当" } else { "非該当" });
    json!({"InternationalRegulations": [{
        "RegulationName": [{
            "UnNo": un,
            "ProperShippingName": t.proper_shipping_name,
            "DangerReleasingSubstance": t.hazard_class,
            "PackingGroup": t.packing_group,
            "SubsidiaryRisk": t.subsidiary_classes.first(),
        }],
        "MarinePollutant": marine,
    }]})
}

fn regulatory(x: &StructuredDocument) -> Value {
    let entry = |d: &crate::Designation| {
        let id = d.component_id.as_ref()?;
        let c = x
            .document
            .composition
            .components
            .iter()
            .find(|c| &c.id == id)?;
        c.cas.as_ref()?;
        Some(json!({
            "SubstanceIdentifiers": substance(x, c),
            "Classification": d.designation,
            "JPSNo": d.management_number,
            "isApplicable": d.listed,
        }))
    };
    let of = |law: Law| -> Vec<Value> {
        let all = x.details.designations.iter();
        all.filter(|d| d.law == law).filter_map(entry).collect()
    };
    json!({
        "PRTRLaw": {"Composition": of(Law::JpPrtr)},
        "ISHA": {"ISHAregulation": [{"Composition": of(Law::JpIshl)}]},
        "PDSCA": {"Composition": of(Law::JpPdscl)},
    })
}

/// Compare the document with what reading `json` back gives.
fn losses(document: &StructuredDocument, json: &str) -> Result<Vec<MhlwItem>, Error> {
    let source = document.document.sources.get(SOURCE).cloned();
    let back = from_mhlw(json, source)?.document;
    let tree = |d: &StructuredDocument| -> Result<Value, Error> {
        let mut v: Value = serde_json::from_str(&d.to_json()?).map_err(fail)?;
        strip(&mut v);
        if let Some(o) = v.as_object_mut() {
            o.remove("schema_version");
        }
        Ok(v)
    };
    let mut out = Vec::new();
    let document = &without_kinds(document, &mut out);
    missing(&tree(document)?, &tree(&back)?, "", &mut out);
    Ok(out)
}

/// The format has no place for how a value was determined, so it reads back
/// without one. Report that, and compare the rest of the value.
fn without_kinds(document: &StructuredDocument, out: &mut Vec<MhlwItem>) -> StructuredDocument {
    let mut copy = document.clone();
    let properties = std::mem::take(&mut copy.document.properties);
    for (i, p) in properties.into_iter().enumerate() {
        let Some(value) = p.value.clone() else {
            copy.document.properties.push(p);
            continue;
        };
        out.push(MhlwItem {
            path: format!("properties.{i}.kind"),
            value: format!("{:?}", p.kind),
        });
        copy.details
            .unclassified_values
            .push(crate::UnclassifiedValue {
                section: p.section,
                name: p.name,
                value,
                unit: p.unit,
                conditions: p.conditions,
                method: p.method,
                references: p.references,
            });
    }
    copy
}

/// Component ids are renumbered on import, and section text is carried under
/// `AdditionalInfo`; neither is a loss.
fn strip(v: &mut Value) {
    match v {
        Value::Object(o) => {
            o.remove("component_id");
            if o.contains_key("concentration") || o.contains_key("inchikey") {
                o.remove("id");
                o.remove("references");
            }
            if o.contains_key("number") || o.contains_key("section") {
                o.remove("text");
                o.remove("references");
            }
            o.values_mut().for_each(strip);
        }
        Value::Array(a) => a.iter_mut().for_each(strip),
        _ => {}
    }
}

fn report(path: String, v: &Value, out: &mut Vec<MhlwItem>) {
    if !empty(v) {
        let value = v.as_str().map_or_else(|| v.to_string(), str::to_string);
        out.push(MhlwItem { path, value });
    }
}

fn missing(a: &Value, b: &Value, path: &str, out: &mut Vec<MhlwItem>) {
    let join = |key: &str| match path {
        "" => key.to_string(),
        _ => format!("{path}.{key}"),
    };
    match a {
        Value::Object(o) => {
            let none = Map::new();
            let other = b.as_object().unwrap_or(&none);
            for (k, v) in o {
                missing(v, other.get(k).unwrap_or(&Value::Null), &join(k), out);
            }
        }
        Value::Array(list) => {
            let other = b.as_array().map(Vec::as_slice).unwrap_or_default();
            // Lists of equal length are compared item by item.
            let aligned = list.len() == other.len();
            for (i, v) in list.iter().enumerate() {
                if aligned {
                    missing(v, &other[i], &join(&i.to_string()), out);
                } else if !other.contains(v) {
                    report(join(&i.to_string()), v, out);
                }
            }
        }
        _ if a != b => report(path.into(), a, out),
        _ => {}
    }
}
