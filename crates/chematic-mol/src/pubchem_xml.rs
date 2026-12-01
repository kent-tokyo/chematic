//! PubChem XML structural projection with original XML retained.
mod writer;
use crate::{PubchemAtom, PubchemBond, PubchemJsonLimits};
use roxmltree::{Document, Node};
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};
pub use writer::write_pubchem_xml;

const NS: &str = "http://www.ncbi.nlm.nih.gov";
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PubchemXmlConformer {
    pub two_d: bool,
    pub positions: Vec<[f64; 3]>,
    /// PubChem coordinate-type codes, including units when supplied.
    pub coordinate_types: Vec<u32>,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PubchemXmlCompound {
    pub cid: Option<u64>,
    #[serde(deserialize_with = "strict_atoms")]
    pub atoms: Vec<PubchemAtom>,
    #[serde(deserialize_with = "strict_bonds")]
    pub bonds: Vec<PubchemBond>,
    pub total_charge: Option<i64>,
    pub conformers: Vec<PubchemXmlConformer>,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PubchemXmlDocument {
    /// Original document; parsed fields are a projection. Use `write_pubchem_xml` to apply supported coordinate edits.
    pub source_xml: String,
    pub compounds: Vec<PubchemXmlCompound>,
}
fn strict_records<'de, D, T>(deserializer: D, keys: &[&str]) -> Result<Vec<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: serde::de::DeserializeOwned,
{
    use serde::de::Error;
    let records = Vec::<Value>::deserialize(deserializer)?;
    for item in &records {
        let obj = item
            .as_object()
            .ok_or_else(|| D::Error::custom("expected a record object"))?;
        if obj.keys().any(|key| !keys.contains(&key.as_str())) {
            return Err(D::Error::custom("unknown structural record field"));
        }
    }
    serde_json::from_value(Value::Array(records)).map_err(D::Error::custom)
}
fn strict_atoms<'de, D: serde::Deserializer<'de>>(
    deserializer: D,
) -> Result<Vec<PubchemAtom>, D::Error> {
    strict_records(
        deserializer,
        &["aid", "atomic_number", "charge", "isotope", "radical"],
    )
}
fn strict_bonds<'de, D: serde::Deserializer<'de>>(
    deserializer: D,
) -> Result<Vec<PubchemBond>, D::Error> {
    strict_records(deserializer, &["aid1", "aid2", "order"])
}
fn err(s: impl std::fmt::Display) -> String {
    format!("PubChem XML: {s}")
}
fn named(n: Node<'_, '_>, name: &str) -> bool {
    n.is_element()
        && n.tag_name().name() == name
        && matches!(n.tag_name().namespace(), None | Some(NS))
}
fn elements<'a, 'i>(n: Node<'a, 'i>, name: &str) -> Vec<Node<'a, 'i>> {
    n.children().filter(|c| named(*c, name)).collect()
}
fn one<'a, 'i>(n: Node<'a, 'i>, name: &str) -> Result<Option<Node<'a, 'i>>, String> {
    let mut it = n.children().filter(|c| named(*c, name));
    let result = it.next();
    if it.next().is_some() {
        return Err(err(format!("duplicate {name}")));
    }
    Ok(result)
}
fn required<'a, 'i>(n: Node<'a, 'i>, name: &str) -> Result<Node<'a, 'i>, String> {
    one(n, name)?.ok_or_else(|| err(format!("missing {name}")))
}
fn path<'a, 'i>(mut n: Node<'a, 'i>, names: &[&str]) -> Result<Node<'a, 'i>, String> {
    for name in names {
        n = required(n, name)?;
    }
    Ok(n)
}
fn scalar<'a>(n: Node<'a, '_>) -> Result<&'a str, String> {
    let permits_enum = matches!(
        n.tag_name().name(),
        "PC-Element" | "PC-BondType" | "PC-CoordinateType" | "PC-AtomRadical_type"
    );
    if n.attributes()
        .any(|a| a.namespace().is_some() || a.name() != "value" || !permits_enum)
        || n.children()
            .any(|x| x.is_element() || x.is_comment() || x.is_pi())
        || n.children().filter(|x| x.is_text()).count() != 1
    {
        return Err(err("invalid scalar content"));
    }
    n.text()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| err("empty scalar"))
}
fn integer<T: std::str::FromStr>(n: Node<'_, '_>) -> Result<T, String> {
    scalar(n)?.parse().map_err(|_| err("invalid integer"))
}
fn checked_elements<'a, 'i>(n: Node<'a, 'i>, name: &str) -> Result<Vec<Node<'a, 'i>>, String> {
    if n.children().any(|c| c.is_element() && !named(c, name)) {
        return Err(err(format!("unexpected child in {}", n.tag_name().name())));
    }
    Ok(elements(n, name))
}
fn numbers(n: Node<'_, '_>, name: &str) -> Result<Vec<u32>, String> {
    checked_elements(n, name)?
        .into_iter()
        .map(|node| {
            let code: u32 = integer(node)?;
            if let Some(label) = node.attribute("value") {
                let expected = match name {
                    "PC-Element" => match code {
                        252 => Some("lp".to_owned()),
                        253 => Some("r".to_owned()),
                        254 => Some("d".to_owned()),
                        255 => Some("a".to_owned()),
                        _ => u8::try_from(code)
                            .ok()
                            .and_then(chematic_core::Element::from_atomic_number)
                            .map(|e| e.symbol().to_ascii_lowercase()),
                    },
                    "PC-BondType" => match code {
                        1 => Some("single"),
                        2 => Some("double"),
                        3 => Some("triple"),
                        4 => Some("quadruple"),
                        5 => Some("dative"),
                        6 => Some("complex"),
                        7 => Some("ionic"),
                        255 => Some("unknown"),
                        _ => None,
                    }
                    .map(str::to_owned),
                    "PC-CoordinateType" => match code {
                        1 => Some("twod"),
                        2 => Some("threed"),
                        3 => Some("submitted"),
                        4 => Some("experimental"),
                        5 => Some("computed"),
                        6 => Some("standardized"),
                        7 => Some("augmented"),
                        8 => Some("aligned"),
                        9 => Some("compact"),
                        10 => Some("units-angstroms"),
                        11 => Some("units-nanometers"),
                        12 => Some("units-pixel"),
                        13 => Some("units-points"),
                        14 => Some("units-stdbonds"),
                        255 => Some("units-unknown"),
                        _ => None,
                    }
                    .map(str::to_owned),
                    _ => return Err(err("unexpected enum attribute")),
                };
                if expected.as_deref() != Some(label) {
                    return Err(err("enum name and code disagree"));
                }
            }
            Ok(code)
        })
        .collect()
}
fn reals(n: Node<'_, '_>, name: &str) -> Result<Vec<f64>, String> {
    checked_elements(n, name)?
        .into_iter()
        .map(|n| {
            let v = chematic_3d::xyz::parse_xyz_real(scalar(n)?)
                .map_err(|e| err(format!("invalid coordinate: {e}")))?;
            if !v.is_finite() {
                return Err(err("non-finite coordinate"));
            }
            Ok(v)
        })
        .collect()
}
fn radical_projection(list: Node<'_, '_>) -> Result<Vec<Value>, String> {
    let mut entries = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for n in checked_elements(list, "PC-AtomRadical")? {
        let aid: u32 = integer(required(n, "PC-AtomRadical_aid")?)?;
        let type_node = required(n, "PC-AtomRadical_type")?;
        let typ: u32 = integer(type_node)?;
        if let Some(label) = type_node.attribute("value") {
            let expected = match typ {
                1 => Some("singlet"),
                2 => Some("doublet"),
                3 => Some("triplet"),
                4 => Some("quartet"),
                5 => Some("quintet"),
                6 => Some("hextet"),
                7 => Some("heptet"),
                8 => Some("octet"),
                255 => Some("none"),
                _ => None,
            };
            if expected != Some(label) {
                return Err(err("radical name and code disagree"));
            }
        }
        if !seen.insert(aid) {
            return Err(err("duplicate atom radical"));
        }
        entries.push(json!({"aid":aid,"type":typ}));
    }
    Ok(entries)
}

fn atom_projection(c: Node<'_, '_>) -> Result<Value, String> {
    let atoms = path(c, &["PC-Compound_atoms", "PC-Atoms"])?;
    let aids = numbers(required(atoms, "PC-Atoms_aid")?, "PC-Atoms_aid_E")?;
    if aids.is_empty() || aids.len() > 100_000 || aids.contains(&0) {
        return Err(err("invalid atom IDs or count"));
    }
    let atomic_elements = numbers(required(atoms, "PC-Atoms_element")?, "PC-Element")?;
    let mut atom_obj = Map::new();
    atom_obj.insert("aid".into(), json!(aids));
    atom_obj.insert("element".into(), json!(atomic_elements));
    for (tag, key) in [
        ("PC-Atoms_charge", "charge"),
        ("PC-Atoms_isotope", "isotope"),
    ] {
        if let Some(list) = one(atoms, tag)? {
            let mut entries = Vec::new();
            let mut seen = std::collections::HashSet::new();
            for n in checked_elements(list, "PC-AtomInt")? {
                let aid: u32 = integer(required(n, "PC-AtomInt_aid")?)?;
                let v: i64 = integer(required(n, "PC-AtomInt_value")?)?;
                if !seen.insert(aid) {
                    return Err(err("duplicate per-atom value"));
                }
                entries.push(json!({"aid":aid,"value":v}));
            }
            atom_obj.insert(key.into(), json!(entries));
        }
    }
    if let Some(list) = one(atoms, "PC-Atoms_radical")? {
        let entries = radical_projection(list)?;
        atom_obj.insert("radical".into(), json!(entries));
    }
    Ok(Value::Object(atom_obj))
}

fn coordinates_projection(c: Node<'_, '_>) -> Result<Option<Value>, String> {
    if let Some(coords) = one(c, "PC-Compound_coords")? {
        let mut sets = Vec::new();
        for set in checked_elements(coords, "PC-Coordinates")? {
            let types = numbers(required(set, "PC-Coordinates_type")?, "PC-CoordinateType")?;
            if types.contains(&1) == types.contains(&2) {
                return Err(err("coordinate dimension must be explicit and unambiguous"));
            }
            let unit_types = types
                .iter()
                .copied()
                .filter(|n| (10..=14).contains(n) || *n == 255)
                .collect::<std::collections::HashSet<_>>();
            if unit_types.len() > 1 {
                return Err(err("conflicting coordinate units"));
            }
            let aids = numbers(required(set, "PC-Coordinates_aid")?, "PC-Coordinates_aid_E")?;
            if aids
                .iter()
                .copied()
                .collect::<std::collections::HashSet<_>>()
                .len()
                != aids.len()
            {
                return Err(err("duplicate coordinate atom IDs"));
            }
            let mut conformers = Vec::new();
            for conf in
                checked_elements(required(set, "PC-Coordinates_conformers")?, "PC-Conformer")?
            {
                let x = reals(required(conf, "PC-Conformer_x")?, "PC-Conformer_x_E")?;
                let y = reals(required(conf, "PC-Conformer_y")?, "PC-Conformer_y_E")?;
                let mut m = Map::new();
                m.insert("x".into(), json!(x));
                m.insert("y".into(), json!(y));
                if let Some(z) = one(conf, "PC-Conformer_z")? {
                    m.insert("z".into(), json!(reals(z, "PC-Conformer_z_E")?));
                } else if types.contains(&2) {
                    return Err(err("3D conformer lacks z coordinates"));
                }
                conformers.push(Value::Object(m));
            }
            sets.push(json!({"type":types,"aid":aids,"conformers":conformers}));
        }
        return Ok(Some(json!(sets)));
    }
    Ok(None)
}

fn compound(c: Node<'_, '_>) -> Result<Value, String> {
    let mut out = Map::new();
    if let Some(id) = one(c, "PC-Compound_id")? {
        let typ = path(id, &["PC-CompoundType", "PC-CompoundType_id"])?;
        if let Some(cid) = one(typ, "PC-CompoundType_id_cid")? {
            let cid: u64 = integer(cid)?;
            out.insert("id".into(), json!({"id":{"cid":cid}}));
        }
    }
    out.insert("atoms".into(), atom_projection(c)?);
    if let Some(b) = one(c, "PC-Compound_bonds")? {
        let bonds = required(b, "PC-Bonds")?;
        let a = numbers(required(bonds, "PC-Bonds_aid1")?, "PC-Bonds_aid1_E")?;
        let b = numbers(required(bonds, "PC-Bonds_aid2")?, "PC-Bonds_aid2_E")?;
        let order = numbers(required(bonds, "PC-Bonds_order")?, "PC-BondType")?;
        out.insert("bonds".into(), json!({"aid1":a,"aid2":b,"order":order}));
    }
    if let Some(charge) = one(c, "PC-Compound_charge")? {
        let n: i64 = integer(charge)?;
        out.insert("charge".into(), json!(n));
    }
    if let Some(coords) = coordinates_projection(c)? {
        out.insert("coords".into(), coords);
    }
    Ok(Value::Object(out))
}
/// Project compound structures and all complete conformers from an NCBI
/// PC-Compounds XML document. Original XML remains available as a snapshot.
pub fn parse_pubchem_xml(text: &str) -> Result<PubchemXmlDocument, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let xml = Document::parse(text).map_err(err)?;
    if xml.descendants().filter(|n| n.is_element()).count() > 1_000_000 {
        return Err(err("element limit exceeded"));
    }
    let root = xml.root_element();
    let namespace = root.tag_name().namespace();
    if xml
        .descendants()
        .filter(|n| n.is_element())
        .any(|n| n.tag_name().namespace() != namespace)
    {
        return Err(err("mixed element namespaces"));
    }
    if !named(root, "PC-Compounds") {
        return Err(err("expected PC-Compounds root"));
    }
    if root
        .children()
        .filter(|n| n.is_element())
        .any(|n| !named(n, "PC-Compound"))
    {
        return Err(err("unsupported root content"));
    }
    let items = elements(root, "PC-Compound");
    if items.is_empty() || items.len() > 1000 {
        return Err(err("invalid compound count"));
    }
    let projected: Vec<_> = items.into_iter().map(compound).collect::<Result<_, _>>()?;
    let coordinate_types: Vec<Vec<Vec<u32>>> = projected
        .iter()
        .map(|item| {
            item.get("coords")
                .and_then(Value::as_array)
                .into_iter()
                .flatten()
                .flat_map(|set| {
                    let types: Vec<u32> = set["type"]
                        .as_array()
                        .expect("constructed types")
                        .iter()
                        .map(|v| v.as_u64().expect("constructed code") as u32)
                        .collect();
                    let count = set["conformers"]
                        .as_array()
                        .expect("constructed conformers")
                        .len();
                    std::iter::repeat_n(types, count)
                })
                .collect()
        })
        .collect();
    let synthetic = json!({"PC_Compounds":projected}).to_string();
    let limits = PubchemJsonLimits {
        max_input_bytes: 64 * 1024 * 1024,
        max_compounds: 1000,
        max_atoms: 100_000,
    };
    let compounds = crate::parse_pubchem_json_with_limits(&synthetic, &limits)
        .map_err(err)?
        .into_iter()
        .zip(coordinate_types)
        .map(|(c, types)| PubchemXmlCompound {
            cid: c.cid,
            atoms: c.atoms,
            bonds: c.bonds,
            total_charge: c.total_charge,
            conformers: c
                .conformers
                .into_iter()
                .zip(types)
                .map(|(conf, coordinate_types)| PubchemXmlConformer {
                    two_d: conf.two_d,
                    positions: conf.positions,
                    coordinate_types,
                })
                .collect(),
        })
        .collect();
    Ok(PubchemXmlDocument {
        source_xml: text.to_owned(),
        compounds,
    })
}

#[cfg(test)]
mod tests;
