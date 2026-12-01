//! CML reaction exchange for single-step molecular reactions.
use chematic_rxn::{ComponentRole, ContentOrigin, Reaction, ReactionCondition, ReactionDocument};
use roxmltree::{Document, Node};
use serde::{Deserialize, Serialize};

/// A reaction and its optional atom-ordered CML coordinates.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CmlReactionDocument {
    pub reaction: ReactionDocument,
    /// The CML reaction element's ID, distinct from internal document IDs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reaction_id: Option<String>,
    /// The CML reaction element's human-readable title.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reaction_title: Option<String>,
    /// XML semantics for typed conditions, keyed by `ReactionCondition::key`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub condition_metadata: Vec<CmlConditionMetadata>,
    /// Agent component IDs represented by CML spectatorList, rather than substanceList.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spectator_component_ids: Vec<String>,
    pub geometries: Vec<CmlReactionGeometry>,
}

/// A namespace-qualified CML attribute value, independent of its XML prefix.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CmlQualifiedName {
    pub namespace_uri: String,
    pub local_name: String,
}

/// Optional CML scalar semantics associated with a named reaction condition.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CmlConditionMetadata {
    pub condition_key: String,
    pub title_present: bool,
    pub units: Option<CmlQualifiedName>,
    pub data_type: Option<CmlQualifiedName>,
    pub dict_ref: Option<CmlQualifiedName>,
}

fn ncname_ascii(s: &str) -> bool {
    let mut bytes = s.bytes();
    bytes
        .next()
        .is_some_and(|b| b.is_ascii_alphabetic() || b == b'_')
        && bytes.all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b'.'))
}

fn qualified_name(node: Node<'_, '_>, value: &str) -> Result<CmlQualifiedName, String> {
    let (prefix, local_name) = value
        .split_once(':')
        .ok_or_else(|| failure("qualified condition attribute requires a namespace prefix"))?;
    if !ncname_ascii(prefix) || !ncname_ascii(local_name) {
        return Err(failure("unsupported qualified condition name"));
    }
    let namespace_uri = node
        .lookup_namespace_uri(Some(prefix))
        .filter(|s| !s.is_empty())
        .ok_or_else(|| failure("unbound condition namespace prefix"))?;
    if matches!(
        namespace_uri,
        "http://www.w3.org/XML/1998/namespace" | "http://www.w3.org/2000/xmlns/"
    ) {
        return Err(failure("reserved condition namespace"));
    }
    Ok(CmlQualifiedName {
        namespace_uri: namespace_uri.to_owned(),
        local_name: local_name.to_owned(),
    })
}

fn qualified_key(name: &CmlQualifiedName) -> String {
    format!("{{{}}}{}", name.namespace_uri, name.local_name)
}

fn append_qname_attribute(
    out: &mut String,
    attr: &str,
    prefix: &str,
    name: &CmlQualifiedName,
) -> Result<(), String> {
    if !ncname_ascii(&name.local_name)
        || name.namespace_uri.is_empty()
        || matches!(
            name.namespace_uri.as_str(),
            "http://www.w3.org/XML/1998/namespace" | "http://www.w3.org/2000/xmlns/"
        )
    {
        return Err(failure("invalid condition qualified name"));
    }
    out.push_str(&format!(
        " xmlns:{prefix}=\"{}\" {attr}=\"{prefix}:{}\"",
        xml_attribute(&name.namespace_uri)?,
        name.local_name
    ));
    Ok(())
}

/// Coordinates for one component, in the atom order of its SMILES.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CmlReactionGeometry {
    pub component_id: String,
    pub coordinates_2d: Option<Vec<[f64; 2]>>,
    pub coordinates_3d: Option<Vec<[f64; 3]>>,
}

#[derive(Debug, Clone, Default)]
struct Geometry {
    coordinates_2d: Option<Vec<[f64; 2]>>,
    coordinates_3d: Option<Vec<[f64; 3]>>,
}

// Preserve XML attribute whitespace with character references: literal tabs and
// line breaks in attributes are normalized by XML parsers.
fn xml_attribute(value: &str) -> Result<String, String> {
    let mut out = String::new();
    for c in value.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '"' => out.push_str("&quot;"),
            '\t' => out.push_str("&#9;"),
            '\n' => out.push_str("&#10;"),
            '\r' => out.push_str("&#13;"),
            c if matches!(c as u32, 0x20..=0xd7ff | 0xe000..=0xfffd | 0x10000..=0x10ffff) => {
                out.push(c)
            }
            _ => {
                return Err(failure(
                    "attribute contains a character forbidden by XML 1.0",
                ));
            }
        }
    }
    Ok(out)
}

fn failure(detail: impl Into<String>) -> String {
    format!("CML reaction: {}", detail.into())
}
fn elements<'a, 'input>(node: Node<'a, 'input>) -> Vec<Node<'a, 'input>> {
    node.children().filter(|n| n.is_element()).collect()
}
fn has_text(node: Node<'_, '_>) -> bool {
    node.children()
        .any(|n| n.is_text() && !n.text().unwrap_or("").trim().is_empty())
}
fn plain(node: Node<'_, '_>, tag: &str, attributes: &[&str]) -> Result<(), String> {
    if !node.is_element()
        || node.tag_name().name() != tag
        || node
            .tag_name()
            .namespace()
            .is_some_and(|ns| ns != "http://www.xml-cml.org/schema")
        || node
            .attributes()
            .any(|a| a.namespace().is_some() || !attributes.contains(&a.name()))
        || has_text(node)
    {
        return Err(failure(format!("unsupported {tag} content")));
    }
    Ok(())
}
// The underlying CML graph reader does not accept prefixed element names. Build
// an unprefixed projection only after validating every element and attribute.
fn write_projection(node: Node<'_, '_>, out: &mut String) {
    use std::fmt::Write;
    let tag = node.tag_name().name();
    write!(out, "<{tag}").unwrap();
    for attribute in node.attributes() {
        let value = attribute
            .value()
            .replace('&', "&amp;")
            .replace('"', "&quot;")
            .replace('<', "&lt;")
            .replace('>', "&gt;");
        write!(out, " {}=\"{}\"", attribute.name(), value).unwrap();
    }
    out.push('>');
    for child in elements(node) {
        write_projection(child, out);
    }
    write!(out, "</{tag}>").unwrap();
}
fn checked_smiles_order(
    mol: &chematic_core::Molecule,
) -> Result<Vec<chematic_core::AtomIdx>, String> {
    let (smiles, order) = chematic_smiles::write_with_atom_order(mol);
    let roundtrip = chematic_smiles::parse(&smiles).map_err(|e| failure(e.to_string()))?;
    if order.len() != mol.atom_count()
        || roundtrip.atom_count() != mol.atom_count()
        || roundtrip.bond_count() != mol.bond_count()
        || !mol.stereo_groups().is_empty()
    {
        return Err(failure(
            "molecule has attributes unsupported by reaction SMILES",
        ));
    }
    let mut inverse = vec![usize::MAX; order.len()];
    for (new_index, old_index) in order.iter().enumerate() {
        let old = old_index.0 as usize;
        if old >= inverse.len() || inverse[old] != usize::MAX {
            return Err(failure("invalid SMILES atom order"));
        }
        let new_atom = chematic_core::AtomIdx(new_index as u32);
        let mut before = mol.atom(*old_index).clone();
        let mut after = roundtrip.atom(new_atom).clone();
        before.hydrogen_count = Some(chematic_core::implicit_hcount(mol, *old_index));
        after.hydrogen_count = Some(chematic_core::implicit_hcount(&roundtrip, new_atom));
        if before != after {
            return Err(failure(
                "molecule has attributes unsupported by reaction SMILES",
            ));
        }
        inverse[old] = new_index;
    }
    let mut edges = std::collections::HashMap::new();
    for (_, bond) in mol.bonds() {
        let a = inverse[bond.atom1.0 as usize];
        let b = inverse[bond.atom2.0 as usize];
        if edges.insert((a.min(b), a.max(b)), bond.order).is_some() {
            return Err(failure("multiple bonds between the same atoms"));
        }
    }
    for (_, bond) in roundtrip.bonds() {
        let a = bond.atom1.0 as usize;
        let b = bond.atom2.0 as usize;
        if edges.remove(&(a.min(b), a.max(b))) != Some(bond.order) {
            return Err(failure("molecule has bonds unsupported by reaction SMILES"));
        }
    }
    if !edges.is_empty() {
        return Err(failure("molecule has bonds unsupported by reaction SMILES"));
    }
    Ok(order)
}

fn validate_bond_array(child: Node<'_, '_>) -> Result<(), String> {
    plain(child, "bondArray", &[])?;
    for bond in elements(child) {
        plain(bond, "bond", &["atomRefs2", "order"])?;
        if bond
            .attribute("atomRefs2")
            .is_none_or(|refs| refs.split_whitespace().count() != 2)
        {
            return Err(failure("bond requires exactly two atom references"));
        }
        if !elements(bond).is_empty() {
            return Err(failure("unsupported bond child content"));
        }
    }
    Ok(())
}

fn molecule(
    node: Node<'_, '_>,
    allow_geometry: bool,
) -> Result<(chematic_core::Molecule, Geometry), String> {
    let mut coordinates_2d = Vec::new();
    let mut coordinates_3d = Vec::new();
    let mut dimensions = None;
    plain(node, "molecule", &["id"])?;
    for child in elements(node) {
        match child.tag_name().name() {
            "atomArray" => {
                plain(child, "atomArray", &[])?;
                for atom in elements(child) {
                    plain(
                        atom,
                        "atom",
                        &[
                            "id",
                            "elementType",
                            "formalCharge",
                            "isotopeNumber",
                            "hydrogenCount",
                            "x2",
                            "y2",
                            "x3",
                            "y3",
                            "z3",
                        ],
                    )?;
                    if atom.attribute("elementType").is_none_or(str::is_empty) {
                        return Err(failure("atom requires elementType"));
                    }
                    let parse_coordinates = |keys: &[&str]| -> Result<Option<Vec<f64>>, String> {
                        let present = keys
                            .iter()
                            .filter(|key| atom.attribute(**key).is_some())
                            .count();
                        if present == 0 {
                            return Ok(None);
                        }
                        if !allow_geometry || present != keys.len() {
                            return Err(failure("incomplete or unsupported coordinates"));
                        }
                        keys.iter()
                            .map(|key| {
                                let value: f64 = atom
                                    .attribute(*key)
                                    .unwrap()
                                    .parse()
                                    .map_err(|_| failure("invalid coordinate"))?;
                                if !value.is_finite() {
                                    return Err(failure("non-finite coordinate"));
                                }
                                Ok(value)
                            })
                            .collect::<Result<Vec<_>, _>>()
                            .map(Some)
                    };
                    let xy = parse_coordinates(&["x2", "y2"])?;
                    let xyz = parse_coordinates(&["x3", "y3", "z3"])?;
                    let this_dimensions = (xy.is_some(), xyz.is_some());
                    if dimensions.is_some_and(|d| d != this_dimensions) {
                        return Err(failure("inconsistent coordinates across atoms"));
                    }
                    dimensions = Some(this_dimensions);
                    if let Some(xy) = xy {
                        coordinates_2d.push([xy[0], xy[1]]);
                    }
                    if let Some(xyz) = xyz {
                        coordinates_3d.push([xyz[0], xyz[1], xyz[2]]);
                    }
                    if !elements(atom).is_empty() {
                        return Err(failure("unsupported atom child content"));
                    }
                }
            }
            "bondArray" => {
                validate_bond_array(child)?;
            }
            _ => return Err(failure("unsupported molecule content")),
        }
    }
    let mut source = String::new();
    write_projection(node, &mut source);
    let (mol, _coords) = crate::parse_cml_strict(&source).map_err(|e| failure(e.to_string()))?;
    // SMILES DFS may visit atoms and bonds in a different order than CML.
    // Use the writer's explicit permutation and verify the mapped graph before
    // associating coordinates with the resulting component SMILES.
    let order = checked_smiles_order(&mol)?;
    let geometry = Geometry {
        coordinates_2d: dimensions.and_then(|d| {
            d.0.then(|| order.iter().map(|i| coordinates_2d[i.0 as usize]).collect())
        }),
        coordinates_3d: dimensions.and_then(|d| {
            d.1.then(|| order.iter().map(|i| coordinates_3d[i.0 as usize]).collect())
        }),
    };
    // from_reaction uses the same SMILES writer and thus this same atom order.
    Ok((mol, geometry))
}
// Convert a decimal/scientific spelling exactly; binary floats can round a
// fractional count into an integer and silently alter stoichiometry.
fn positive_count(text: &str) -> Result<u32, String> {
    let value = text.trim().strip_prefix('+').unwrap_or(text.trim());
    let (mantissa, exponent) = match value.split_once(['e', 'E']) {
        Some((m, e)) => (
            m,
            e.parse::<i32>()
                .map_err(|_| failure("invalid count exponent"))?,
        ),
        None => (value, 0),
    };
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    if (whole.is_empty() && fraction.is_empty())
        || !whole
            .bytes()
            .chain(fraction.bytes())
            .all(|b| b.is_ascii_digit())
    {
        return Err(failure("invalid count"));
    }
    let digits = format!("{whole}{fraction}");
    let significant = digits.trim_start_matches('0');
    if significant.is_empty() {
        return Err(failure("count must be positive"));
    }
    let shift = i64::from(exponent) - fraction.len() as i64;
    let integer = if shift < 0 {
        let removed = usize::try_from(-shift).map_err(|_| failure("fractional count"))?;
        if removed > significant.len()
            || !significant.as_bytes()[significant.len() - removed..]
                .iter()
                .all(|b| *b == b'0')
        {
            return Err(failure("fractional count"));
        }
        &significant[..significant.len() - removed]
    } else {
        significant
    };
    if integer.is_empty() || integer.len() > 10 || shift > 10 {
        return Err(failure("count is out of range"));
    }
    let mut count = integer
        .parse::<u32>()
        .map_err(|_| failure("count is out of range"))?;
    for _ in 0..shift.max(0) {
        count = count
            .checked_mul(10)
            .ok_or_else(|| failure("count is out of range"))?;
    }
    if count == 0 {
        return Err(failure("count must be positive"));
    }
    Ok(count)
}
fn read_list(
    node: Node<'_, '_>,
    role: ComponentRole,
    known: &std::collections::HashMap<String, Node<'_, '_>>,
    used: &mut std::collections::HashSet<String>,
    values: (&mut Vec<u32>, &mut Vec<Geometry>),
    reaction: &mut Reaction,
    allow_geometry: bool,
) -> Result<(), String> {
    let tag = node.tag_name().name();
    plain(node, tag, &[])?;
    for component in elements(node) {
        let (coefficient, molnode, direct_reference) = if component.tag_name().name() == "molecule"
        {
            (1, component, None)
        } else {
            let allowed_attributes: &[&str] = if role == ComponentRole::Agent {
                &["ref"]
            } else {
                &["count", "ref"]
            };
            plain(component, tag.trim_end_matches("List"), allowed_attributes)?;
            let coefficient = component
                .attribute("count")
                .map(positive_count)
                .transpose()?
                .unwrap_or(1);
            let children = elements(component);
            if let Some(id) = component.attribute("ref") {
                if !children.is_empty() {
                    return Err(failure(
                        "component cannot contain both a reference and a molecule",
                    ));
                }
                (coefficient, component, Some(id))
            } else {
                if children.len() != 1 {
                    return Err(failure("component needs exactly one molecule"));
                }
                (coefficient, children[0], None)
            }
        };
        let reference = if direct_reference.is_some() {
            direct_reference
        } else if let Some(id) = molnode.attribute("ref") {
            plain(molnode, "molecule", &["ref"])?;
            if !elements(molnode).is_empty() {
                return Err(failure("invalid molecule reference content"));
            }
            Some(id)
        } else {
            None
        };
        let (mol, geometry) = if let Some(id) = reference {
            used.insert(id.to_string());
            molecule(
                *known
                    .get(id)
                    .ok_or_else(|| failure("unknown molecule reference"))?,
                allow_geometry,
            )?
        } else {
            molecule(molnode, allow_geometry)?
        };
        values.1.push(geometry);
        values.0.push(coefficient);
        match role {
            ComponentRole::Reactant => reaction.reactants.push(mol),
            ComponentRole::Agent => reaction.agents.push(mol),
            ComponentRole::Product => reaction.products.push(mol),
        }
    }
    Ok(())
}
fn single_reaction<'a, 'input>(list: Node<'a, 'input>) -> Result<Node<'a, 'input>, String> {
    plain(list, "reactionList", &[])?;
    let children = elements(list);
    if children.len() != 1 {
        return Err(failure("reactionList requires exactly one reaction"));
    }
    Ok(children[0])
}
/// Read or write a single-step CML Reaction graph using inline molecules or moleculeList references.
/// Metadata, coordinates and reaction features not represented by ReactionDocument are refused.
pub fn parse_cml_reaction(text: &str) -> Result<ReactionDocument, String> {
    Ok(parse_reaction(text, false)?.reaction)
}

/// Read a CML reaction while retaining complete 2D and/or 3D coordinates.
pub fn parse_cml_reaction_geometry(text: &str) -> Result<CmlReactionDocument, String> {
    parse_reaction(text, true)
}

fn resolve_reaction_root<'a, 'i>(
    root: Node<'a, 'i>,
) -> Result<
    (
        Node<'a, 'i>,
        std::collections::HashMap<String, Node<'a, 'i>>,
    ),
    String,
> {
    let mut known = std::collections::HashMap::new();
    let rxn = match root.tag_name().name() {
        "cml" | "mechanism" => {
            plain(root, root.tag_name().name(), &[])?;
            let mut reaction_node = None;
            for child in elements(root) {
                match child.tag_name().name() {
                    "moleculeList" => {
                        plain(child, "moleculeList", &[])?;
                        for m in elements(child) {
                            if m.tag_name().name() != "molecule" || m.attribute("ref").is_some() {
                                return Err(failure("moleculeList requires inline molecules"));
                            }
                            let id = m
                                .attribute("id")
                                .filter(|s| !s.is_empty())
                                .ok_or_else(|| failure("moleculeList molecule requires id"))?;
                            if known.insert(id.to_string(), m).is_some() {
                                return Err(failure("duplicate molecule id"));
                            }
                        }
                    }
                    "reactionList" | "reaction" if reaction_node.replace(child).is_none() => {}
                    _ => return Err(failure("unsupported or repeated root content")),
                }
            }
            let child = reaction_node.ok_or_else(|| failure("missing reaction or reactionList"))?;
            if child.tag_name().name() == "reactionList" {
                single_reaction(child)?
            } else {
                child
            }
        }
        "reactionList" => single_reaction(root)?,
        "reaction" => root,
        _ => {
            return Err(failure(
                "expected cml, mechanism, reactionList, or reaction root",
            ));
        }
    };
    Ok((rxn, known))
}

fn parse_condition_list(
    list: Node<'_, '_>,
    conditions: &mut Vec<ReactionCondition>,
    condition_metadata: &mut Vec<CmlConditionMetadata>,
) -> Result<(), String> {
    plain(list, "conditionList", &[])?;
    let children = elements(list);
    if children.is_empty() {
        return Err(failure("empty conditionList"));
    }
    for scalar in children {
        if scalar.tag_name().name() != "scalar"
            || scalar
                .tag_name()
                .namespace()
                .is_some_and(|ns| ns != "http://www.xml-cml.org/schema")
            || scalar.attributes().any(|a| {
                a.namespace().is_some()
                    || !["title", "units", "dataType", "dictRef"].contains(&a.name())
            })
            || !elements(scalar).is_empty()
        {
            return Err(failure("unsupported reaction condition"));
        }
        let units = scalar
            .attribute("units")
            .map(|s| qualified_name(scalar, s))
            .transpose()?;
        let data_type = scalar
            .attribute("dataType")
            .map(|s| qualified_name(scalar, s))
            .transpose()?;
        let dict_ref = scalar
            .attribute("dictRef")
            .map(|s| qualified_name(scalar, s))
            .transpose()?;
        let title = scalar.attribute("title");
        let key = match title {
            Some(title) if !title.is_empty() => title.to_owned(),
            Some(_) => return Err(failure("condition title must not be empty")),
            None => dict_ref
                .as_ref()
                .map(qualified_key)
                .ok_or_else(|| failure("condition scalar requires title or dictRef"))?,
        };
        if title.is_none() || units.is_some() || data_type.is_some() || dict_ref.is_some() {
            condition_metadata.push(CmlConditionMetadata {
                condition_key: key.clone(),
                title_present: title.is_some(),
                units,
                data_type,
                dict_ref,
            });
        }
        let value = scalar
            .children()
            .filter(|n| n.is_text())
            .filter_map(|n| n.text())
            .collect::<String>();
        conditions.push(ReactionCondition { key, value });
    }
    Ok(())
}

fn parse_reaction(text: &str, allow_geometry: bool) -> Result<CmlReactionDocument, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(failure("input exceeds byte limit"));
    }
    let xml = Document::parse(text).map_err(|e| failure(e.to_string()))?;
    if xml.descendants().filter(|n| n.is_element()).count() > 200_000 {
        return Err(failure("XML element limit exceeded"));
    }
    let root = xml.root_element();
    let (rxn, known) = resolve_reaction_root(root)?;
    plain(
        rxn,
        "reaction",
        if allow_geometry {
            &["id", "title"]
        } else {
            &[]
        },
    )?;
    let reaction_id = rxn.attribute("id").map(str::to_owned);
    let reaction_title = rxn.attribute("title").map(str::to_owned);
    let mut reaction = Reaction {
        reactants: Vec::new(),
        agents: Vec::new(),
        products: Vec::new(),
    };
    let mut used = std::collections::HashSet::new();
    let mut coefficients: [Vec<u32>; 3] = std::array::from_fn(|_| Vec::new());
    let mut geometries: [Vec<Geometry>; 3] = std::array::from_fn(|_| Vec::new());
    let mut agent_spectators = Vec::new();
    let mut conditions = Vec::new();
    let mut condition_metadata = Vec::new();
    for list in elements(rxn) {
        if list.tag_name().name() == "conditionList" && allow_geometry {
            parse_condition_list(list, &mut conditions, &mut condition_metadata)?;
            continue;
        }
        let role = match list.tag_name().name() {
            "reactantList" => ComponentRole::Reactant,
            "productList" => ComponentRole::Product,
            "substanceList" => ComponentRole::Agent,
            "spectatorList" if allow_geometry => ComponentRole::Agent,
            _ => return Err(failure("unsupported reaction element")),
        };
        let role_index = match role {
            ComponentRole::Reactant => 0,
            ComponentRole::Agent => 1,
            ComponentRole::Product => 2,
        };
        let agent_count = geometries[1].len();
        read_list(
            list,
            role,
            &known,
            &mut used,
            (&mut coefficients[role_index], &mut geometries[role_index]),
            &mut reaction,
            allow_geometry,
        )?;
        if role_index == 1 {
            agent_spectators.extend(std::iter::repeat_n(
                list.tag_name().name() == "spectatorList",
                geometries[1].len() - agent_count,
            ));
        }
    }
    if used.len() != known.len() {
        return Err(failure("unreferenced molecule"));
    }
    let mut doc = ReactionDocument::from_reaction(&reaction);
    doc.steps[0].origin = ContentOrigin::Authored;
    doc.steps[0].conditions = conditions;
    let mut offsets = [0usize; 3];
    let mut component_geometries = Vec::new();
    let mut spectator_component_ids = Vec::new();
    for component in &mut doc.steps[0].components {
        component.origin = ContentOrigin::Authored;
        let role_index = match component.role {
            ComponentRole::Reactant => 0,
            ComponentRole::Agent => 1,
            ComponentRole::Product => 2,
        };
        if role_index == 1 && agent_spectators[offsets[1]] {
            spectator_component_ids.push(component.id.clone());
        }
        component.coefficient = coefficients[role_index][offsets[role_index]];
        let geometry = &geometries[role_index][offsets[role_index]];
        if geometry.coordinates_2d.is_some() || geometry.coordinates_3d.is_some() {
            component_geometries.push(CmlReactionGeometry {
                component_id: component.id.clone(),
                coordinates_2d: geometry.coordinates_2d.clone(),
                coordinates_3d: geometry.coordinates_3d.clone(),
            });
        }
        offsets[role_index] += 1;
    }
    doc.validate().map_err(|e| failure(e.to_string()))?;
    Ok(CmlReactionDocument {
        reaction: doc,
        reaction_id,
        reaction_title,
        condition_metadata,
        spectator_component_ids,
        geometries: component_geometries,
    })
}
/// Write one-step CML Reaction from a lossless graph-based reaction document.
pub fn write_cml_reaction(doc: &ReactionDocument) -> Result<String, String> {
    write_reaction(doc, &[], None, None, (&[], &[]), false, false)
}

/// Write graph-only CML with molecules directly inside reactant and product lists.
/// Agents and non-unit coefficients are refused because this profile has no
/// lossless representation for them.
pub fn write_cml_reaction_direct(doc: &ReactionDocument) -> Result<String, String> {
    write_reaction(doc, &[], None, None, (&[], &[]), false, true)
}

/// Write a CML reaction with complete atom-ordered 2D and/or 3D coordinates.
pub fn write_cml_reaction_geometry(doc: &CmlReactionDocument) -> Result<String, String> {
    write_reaction(
        &doc.reaction,
        &doc.geometries,
        doc.reaction_id.as_deref(),
        doc.reaction_title.as_deref(),
        (&doc.condition_metadata, &doc.spectator_component_ids),
        true,
        false,
    )
}

/// Write rich CML with direct molecule children, including explicit spectators.
/// Agents without a spectator designation and non-unit coefficients are refused.
pub fn write_cml_reaction_geometry_direct(doc: &CmlReactionDocument) -> Result<String, String> {
    write_reaction(
        &doc.reaction,
        &doc.geometries,
        doc.reaction_id.as_deref(),
        doc.reaction_title.as_deref(),
        (&doc.condition_metadata, &doc.spectator_component_ids),
        true,
        true,
    )
}

fn write_component(
    output: &mut String,
    tag: &str,
    component: &chematic_rxn::ReactionComponent,
    geometry: Option<&CmlReactionGeometry>,
    direct_molecules: bool,
) -> Result<(), String> {
    let mol = chematic_smiles::parse(&component.smiles).map_err(|e| failure(e.to_string()))?;
    let coords2 = geometry.and_then(|g| g.coordinates_2d.as_ref());
    let coords3 = geometry.and_then(|g| g.coordinates_3d.as_ref());
    if coords2
        .is_some_and(|v| v.len() != mol.atom_count() || v.iter().flatten().any(|n| !n.is_finite()))
        || coords3.is_some_and(|v| {
            v.len() != mol.atom_count() || v.iter().flatten().any(|n| !n.is_finite())
        })
    {
        return Err(failure("geometry has invalid coordinates or atom count"));
    }
    let xy = coords2.map(|v| v.iter().map(|p| (p[0], p[1])).collect::<Vec<_>>());
    let xyz = coords3.map(|v| v.iter().map(|p| (p[0], p[1], p[2])).collect::<Vec<_>>());
    let xml = crate::cml::write_cml_geometry(&mol, xy.as_deref(), xyz.as_deref(), None);
    let (written, _) = crate::parse_cml_strict(&xml).map_err(|e| failure(e.to_string()))?;
    let atoms_preserved = mol.atoms().zip(written.atoms()).all(|((i, a), (j, b))| {
        let mut a = a.clone();
        let mut b = b.clone();
        a.hydrogen_count = Some(chematic_core::implicit_hcount(&mol, i));
        b.hydrogen_count = Some(chematic_core::implicit_hcount(&written, j));
        a == b
    });
    if mol.atom_count() != written.atom_count()
        || mol.bond_count() != written.bond_count()
        || !atoms_preserved
        || !mol
            .bonds()
            .map(|(_, b)| b)
            .eq(written.bonds().map(|(_, b)| b))
        || !mol.stereo_groups().is_empty()
    {
        return Err(failure("molecule has attributes unsupported by CML output"));
    }
    let start = xml
        .find("<molecule")
        .ok_or_else(|| failure("generated molecule missing"))?;
    let xml = &xml[start..];
    let count = if component.coefficient == 1 {
        String::new()
    } else {
        format!(" count=\"{}\"", component.coefficient)
    };
    if direct_molecules {
        output.push_str(xml);
        output.push('\n');
    } else {
        output.push_str(&format!(
            "<{}{count}>{}</{}>\n",
            tag.trim_end_matches("List"),
            xml,
            tag.trim_end_matches("List")
        ));
    }
    Ok(())
}

fn write_conditions(
    output: &mut String,
    step: &chematic_rxn::ReactionStep,
    condition_metadata: &[CmlConditionMetadata],
) -> Result<(), String> {
    let mut metadata = std::collections::HashMap::new();
    for entry in condition_metadata {
        if entry.title_present
            && entry.units.is_none()
            && entry.data_type.is_none()
            && entry.dict_ref.is_none()
        {
            return Err(failure("empty condition metadata"));
        }
        if !step
            .conditions
            .iter()
            .any(|condition| condition.key == entry.condition_key)
            || metadata
                .insert(entry.condition_key.as_str(), entry)
                .is_some()
        {
            return Err(failure("unknown or duplicate condition metadata key"));
        }
        if !entry.title_present
            && entry.dict_ref.as_ref().map(qualified_key).as_deref() != Some(&entry.condition_key)
        {
            return Err(failure("untitled condition key must match its dictRef"));
        }
    }
    if !step.conditions.is_empty() {
        output.push_str("<conditionList>\n");
        for condition in &step.conditions {
            let info = metadata.get(condition.key.as_str());
            output.push_str("<scalar");
            if info.is_none_or(|m| m.title_present) {
                output.push_str(" title=\"");
                output.push_str(&xml_attribute(&condition.key)?);
                output.push('"');
            }
            if let Some(info) = info {
                if let Some(ref units) = info.units {
                    append_qname_attribute(output, "units", "cmlunit", units)?;
                }
                if let Some(ref data_type) = info.data_type {
                    append_qname_attribute(output, "dataType", "cmltype", data_type)?;
                }
                if let Some(ref dict_ref) = info.dict_ref {
                    append_qname_attribute(output, "dictRef", "cmldict", dict_ref)?;
                }
            }
            output.push('>');
            output.push_str(&xml_attribute(&condition.value)?);
            output.push_str("</scalar>\n");
        }
        output.push_str("</conditionList>\n");
    }
    Ok(())
}

fn validate_write_document(
    doc: &ReactionDocument,
    allow_conditions: bool,
    direct_molecules: bool,
    spectator_ids: &[String],
) -> Result<(), String> {
    doc.validate().map_err(|e| failure(e.to_string()))?;
    let mut graph_only = doc.clone();
    for step in &mut graph_only.steps {
        if allow_conditions {
            step.conditions.clear();
        }
        for component in &mut step.components {
            if direct_molecules
                && ((component.role == ComponentRole::Agent
                    && !spectator_ids.contains(&component.id))
                    || component.coefficient != 1)
            {
                return Err(failure(
                    "direct-molecule output requires spectator agents and unit coefficients",
                ));
            }
            if component.role == ComponentRole::Agent && component.coefficient != 1 {
                return Err(failure("agent coefficient is unsupported"));
            }
            component.coefficient = 1;
        }
    }
    graph_only
        .to_reaction_smiles()
        .map_err(|e| failure(e.to_string()))?;
    if doc.id != "step-1"
        || doc.steps[0].id != "step-1"
        || doc.steps[0].origin != ContentOrigin::Authored
    {
        return Err(failure(
            "document identifiers or origin cannot be represented in CML Reaction",
        ));
    }
    let step = &doc.steps[0];
    let mut prior = 0;
    let mut counts = [0; 3];
    for component in &step.components {
        let role = match component.role {
            ComponentRole::Reactant => 0,
            ComponentRole::Agent => 1,
            ComponentRole::Product => 2,
        };
        if role < prior {
            return Err(failure("component role order cannot be represented"));
        }
        prior = role;
        counts[role] += 1;
        if component.id
            != format!(
                "{}-{}",
                ["reactant", "agent", "product"][role],
                counts[role]
            )
            || component.origin != ContentOrigin::Authored
        {
            return Err(failure(
                "component identifier or origin cannot be represented",
            ));
        }
    }
    Ok(())
}

fn write_reaction(
    doc: &ReactionDocument,
    geometries: &[CmlReactionGeometry],
    reaction_id: Option<&str>,
    reaction_title: Option<&str>,
    metadata: (&[CmlConditionMetadata], &[String]),
    allow_conditions: bool,
    direct_molecules: bool,
) -> Result<String, String> {
    let (condition_metadata, spectator_ids) = metadata;
    validate_write_document(doc, allow_conditions, direct_molecules, spectator_ids)?;
    let step = &doc.steps[0];
    let mut spectators = std::collections::HashSet::new();
    for id in spectator_ids {
        if !spectators.insert(id.as_str())
            || !step
                .components
                .iter()
                .any(|c| c.id == *id && c.role == ComponentRole::Agent)
        {
            return Err(failure(
                "unknown, duplicate, or non-agent spectator component",
            ));
        }
    }
    let mut geometry_by_id = std::collections::HashMap::new();
    for geometry in geometries {
        if geometry.coordinates_2d.is_none() && geometry.coordinates_3d.is_none() {
            return Err(failure("geometry has no coordinates"));
        }
        if !step
            .components
            .iter()
            .any(|c| c.id == geometry.component_id)
            || geometry_by_id
                .insert(geometry.component_id.as_str(), geometry)
                .is_some()
        {
            return Err(failure("unknown or duplicate geometry component"));
        }
    }
    let mut output =
        String::from("<?xml version=\"1.0\"?>\n<cml xmlns=\"http://www.xml-cml.org/schema\">\n");
    if !direct_molecules {
        output.push_str("<reactionList>");
    }
    output.push_str("<reaction");
    for (name, value) in [("id", reaction_id), ("title", reaction_title)] {
        if let Some(value) = value {
            output.push(' ');
            output.push_str(name);
            output.push_str("=\"");
            output.push_str(&xml_attribute(value)?);
            output.push('"');
        }
    }
    output.push_str(">\n");
    let mut lists: Vec<(&str, Vec<_>)> = Vec::new();
    for component in &step.components {
        let tag = match component.role {
            ComponentRole::Reactant => "reactantList",
            ComponentRole::Product => "productList",
            ComponentRole::Agent if spectators.contains(component.id.as_str()) => "spectatorList",
            ComponentRole::Agent => "substanceList",
        };
        if lists.last().is_none_or(|(previous, _)| *previous != tag) {
            lists.push((tag, Vec::new()));
        }
        lists.last_mut().expect("list just added").1.push(component);
    }
    for (tag, list) in lists {
        output.push_str(&format!("<{tag}>\n"));
        for component in list {
            write_component(
                &mut output,
                tag,
                component,
                geometry_by_id.get(component.id.as_str()).copied(),
                direct_molecules,
            )?;
        }
        output.push_str(&format!("</{tag}>\n"));
    }
    write_conditions(&mut output, step, condition_metadata)?;
    output.push_str("</reaction>");
    if !direct_molecules {
        output.push_str("</reactionList>");
    }
    output.push_str("</cml>\n");
    Ok(output)
}

// CML reaction document boundary.
