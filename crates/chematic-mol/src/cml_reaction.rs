//! CML reaction exchange for single-step molecular reactions.
use chematic_rxn::{ComponentRole, ContentOrigin, Reaction, ReactionDocument};
use roxmltree::{Document, Node};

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
fn molecule(node: Node<'_, '_>) -> Result<chematic_core::Molecule, String> {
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
                        ],
                    )?;
                    if !elements(atom).is_empty() {
                        return Err(failure("unsupported atom child content"));
                    }
                }
            }
            "bondArray" => {
                plain(child, "bondArray", &[])?;
                for bond in elements(child) {
                    plain(bond, "bond", &["atomRefs2", "order"])?;
                    if !elements(bond).is_empty() {
                        return Err(failure("unsupported bond child content"));
                    }
                }
            }
            _ => return Err(failure("unsupported molecule content")),
        }
    }
    let mut source = String::new();
    write_projection(node, &mut source);
    let (mol, coords) = crate::parse_cml_strict(&source).map_err(|e| failure(e.to_string()))?;
    if node.descendants().any(|n| {
        n.is_element()
            && ["x2", "y2", "x3", "y3", "z3"]
                .iter()
                .any(|key| n.attribute(*key).is_some())
    }) {
        return Err(failure(
            "molecular coordinates are not represented in the reaction document",
        ));
    }
    let _ = coords;
    let smiles = chematic_smiles::write(&mol);
    let roundtrip = chematic_smiles::parse(&smiles).map_err(|e| failure(e.to_string()))?;
    if !mol
        .atoms()
        .map(|(_, a)| a)
        .eq(roundtrip.atoms().map(|(_, a)| a))
        || !mol
            .bonds()
            .map(|(_, b)| b)
            .eq(roundtrip.bonds().map(|(_, b)| b))
        || !mol.stereo_groups().is_empty()
    {
        return Err(failure(
            "molecule has attributes unsupported by reaction SMILES",
        ));
    }
    Ok(roundtrip)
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
    tag: &str,
    role: ComponentRole,
    known: &std::collections::HashMap<String, Node<'_, '_>>,
    used: &mut std::collections::HashSet<String>,
    coefficients: &mut Vec<u32>,
    reaction: &mut Reaction,
) -> Result<(), String> {
    plain(node, tag, &[])?;
    for component in elements(node) {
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
        let reference = if let Some(id) = component.attribute("ref") {
            if !children.is_empty() {
                return Err(failure(
                    "component cannot contain both a reference and a molecule",
                ));
            }
            Some(id)
        } else {
            if children.len() != 1 {
                return Err(failure("component needs exactly one molecule"));
            }
            let molnode = children[0];
            if let Some(id) = molnode.attribute("ref") {
                plain(molnode, "molecule", &["ref"])?;
                if !elements(molnode).is_empty() {
                    return Err(failure("invalid molecule reference content"));
                }
                Some(id)
            } else {
                None
            }
        };
        let mol = if let Some(id) = reference {
            used.insert(id.to_string());
            molecule(
                *known
                    .get(id)
                    .ok_or_else(|| failure("unknown molecule reference"))?,
            )?
        } else {
            molecule(children[0])?
        };
        coefficients.push(coefficient);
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
    if text.len() > 16 * 1024 * 1024 {
        return Err(failure("input exceeds byte limit"));
    }
    let xml = Document::parse(text).map_err(|e| failure(e.to_string()))?;
    if xml.descendants().filter(|n| n.is_element()).count() > 200_000 {
        return Err(failure("XML element limit exceeded"));
    }
    let root = xml.root_element();
    let mut known = std::collections::HashMap::new();
    let rxn = match root.tag_name().name() {
        "cml" => {
            plain(root, "cml", &[])?;
            let mut reaction_list = None;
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
                    "reactionList" if reaction_list.replace(child).is_none() => {}
                    _ => return Err(failure("unsupported or repeated root content")),
                }
            }
            let list = reaction_list.ok_or_else(|| failure("missing reactionList"))?;
            single_reaction(list)?
        }
        "reactionList" => single_reaction(root)?,
        "reaction" => root,
        _ => return Err(failure("expected cml, reactionList, or reaction root")),
    };
    plain(rxn, "reaction", &[])?;
    let mut reaction = Reaction {
        reactants: Vec::new(),
        agents: Vec::new(),
        products: Vec::new(),
    };
    let mut used = std::collections::HashSet::new();
    let mut coefficients: [Vec<u32>; 3] = std::array::from_fn(|_| Vec::new());
    for list in elements(rxn) {
        let role = match list.tag_name().name() {
            "reactantList" => ComponentRole::Reactant,
            "productList" => ComponentRole::Product,
            "substanceList" => ComponentRole::Agent,
            _ => return Err(failure("unsupported reaction element")),
        };
        let role_index = match role {
            ComponentRole::Reactant => 0,
            ComponentRole::Agent => 1,
            ComponentRole::Product => 2,
        };
        read_list(
            list,
            list.tag_name().name(),
            role,
            &known,
            &mut used,
            &mut coefficients[role_index],
            &mut reaction,
        )?;
    }
    if used.len() != known.len() {
        return Err(failure("unreferenced molecule"));
    }
    let mut doc = ReactionDocument::from_reaction(&reaction);
    doc.steps[0].origin = ContentOrigin::Authored;
    let mut offsets = [0usize; 3];
    for component in &mut doc.steps[0].components {
        component.origin = ContentOrigin::Authored;
        let role_index = match component.role {
            ComponentRole::Reactant => 0,
            ComponentRole::Agent => 1,
            ComponentRole::Product => 2,
        };
        component.coefficient = coefficients[role_index][offsets[role_index]];
        offsets[role_index] += 1;
    }
    doc.validate().map_err(|e| failure(e.to_string()))?;
    Ok(doc)
}
/// Write one-step CML Reaction from a lossless graph-based reaction document.
pub fn write_cml_reaction(doc: &ReactionDocument) -> Result<String, String> {
    doc.validate().map_err(|e| failure(e.to_string()))?;
    let mut graph_only = doc.clone();
    for step in &mut graph_only.steps {
        for component in &mut step.components {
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
    let mut output = String::from(
        "<?xml version=\"1.0\"?>\n<cml xmlns=\"http://www.xml-cml.org/schema\">\n<reactionList><reaction>\n",
    );
    for (role, tag) in [
        (ComponentRole::Reactant, "reactantList"),
        (ComponentRole::Agent, "substanceList"),
        (ComponentRole::Product, "productList"),
    ] {
        let list: Vec<_> = step.components.iter().filter(|c| c.role == role).collect();
        if list.is_empty() {
            continue;
        }
        output.push_str(&format!("<{tag}>\n"));
        for component in list {
            let mol =
                chematic_smiles::parse(&component.smiles).map_err(|e| failure(e.to_string()))?;
            let xml = crate::write_cml(&mol, None);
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
            output.push_str(&format!(
                "<{}{count}>{}</{}>\n",
                tag.trim_end_matches("List"),
                xml,
                tag.trim_end_matches("List")
            ));
        }
        output.push_str(&format!("</{tag}>\n"));
    }
    output.push_str("</reaction></reactionList></cml>\n");
    Ok(output)
}

// CML reaction document boundary.
