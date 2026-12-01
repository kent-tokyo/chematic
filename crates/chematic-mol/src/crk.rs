//! Chemical Resource Kit single-group 2D/3D structure XML.
use chematic_core::Element;
use roxmltree::{Document, Node};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrkAtom {
    pub id: u32,
    pub atomic_number: u8,
    pub position: [f64; 3],
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrkBond {
    pub from: u32,
    pub to: u32,
    pub order: f64,
    pub style: i32,
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrkRecord {
    /// True for ModelStructure/Structure3D, false for DiagramStructure/Structure2D.
    pub is_3d: bool,
    pub charge: i32,
    pub spin: i32,
    pub atoms: Vec<CrkAtom>,
    pub bonds: Vec<CrkBond>,
}
fn err(s: &str) -> String {
    format!("CRK: {s}")
}
impl CrkRecord {
    fn validate(&self) -> Result<(), String> {
        if self.atoms.is_empty() || self.atoms.len() > 100_000 || self.bonds.len() > 500_000 {
            return Err(err("invalid atom or bond count"));
        }
        let mut ids = HashSet::new();
        for a in &self.atoms {
            if a.id == 0
                || !ids.insert(a.id)
                || Element::from_atomic_number(a.atomic_number).is_none()
                || a.position.iter().any(|v| !v.is_finite())
            {
                return Err(err("invalid atom, ID or position"));
            }
        }
        let mut pairs = HashSet::new();
        for b in &self.bonds {
            let pair = (b.from.min(b.to), b.from.max(b.to));
            if b.from == b.to
                || !ids.contains(&b.from)
                || !ids.contains(&b.to)
                || !pairs.insert(pair)
                || !b.order.is_finite()
                || b.order <= 0.0
            {
                return Err(err("invalid or duplicate bond"));
            }
        }
        Ok(())
    }
}
fn check(node: Node<'_, '_>, name: &str, attrs: &[&str]) -> Result<(), String> {
    if !node.is_element()
        || node.tag_name().name() != name
        || node.tag_name().namespace().is_some()
        || node
            .attributes()
            .any(|a| a.namespace().is_some() || !attrs.contains(&a.name()))
        || node
            .children()
            .any(|n| n.is_text() && n.text().is_some_and(|t| !t.trim().is_empty()))
    {
        return Err(err("unsupported XML element, attributes or text"));
    }
    Ok(())
}
fn children<'a, 'b>(n: Node<'a, 'b>) -> Vec<Node<'a, 'b>> {
    n.children().filter(|n| n.is_element()).collect()
}
fn value<'a>(node: Node<'a, '_>, name: &str) -> Result<&'a str, String> {
    if node.tag_name().name() != name
        || node.tag_name().namespace().is_some()
        || node.attributes().len() != 0
        || node.children().any(|n| !n.is_text())
        || node.children().filter(|n| n.is_text()).count() != 1
    {
        return Err(err("unsupported value element"));
    }
    node.text()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| err("missing value"))
}
fn number<T: std::str::FromStr>(s: &str) -> Result<T, String> {
    s.parse().map_err(|_| err("invalid numeric value"))
}
fn attr<T: std::str::FromStr>(node: Node<'_, '_>, name: &str) -> Result<T, String> {
    number(
        node.attribute(name)
            .ok_or_else(|| err("missing attribute"))?,
    )
}

/// Read one CRK Property with a single Group; unknown data is refused.
pub fn parse_crk(text: &str) -> Result<CrkRecord, String> {
    if text.len() > 16 * 1024 * 1024 {
        return Err(err("input byte limit exceeded"));
    }
    let xml = Document::parse(text).map_err(|e| format!("CRK: {e}"))?;
    if xml.descendants().filter(|n| n.is_element()).count() > 3_000_000 {
        return Err(err("element limit exceeded"));
    }
    let root = xml.root_element();
    check(root, "Property", &["Type"])?;
    let is_3d = match root.attribute("Type") {
        Some("ModelStructure") => true,
        Some("DiagramStructure") => false,
        _ => return Err(err("unsupported Property type")),
    };
    let structure = children(root);
    if structure.len() != 1 {
        return Err(err("expected one structure"));
    }
    check(
        structure[0],
        if is_3d { "Structure3D" } else { "Structure2D" },
        &[],
    )?;
    let groups = children(structure[0]);
    if groups.len() != 1 {
        return Err(err("expected one group"));
    }
    let group = groups[0];
    check(group, "Group", &["Charge", "Spin"])?;
    let mut record = CrkRecord {
        is_3d,
        charge: attr(group, "Charge")?,
        spin: attr(group, "Spin")?,
        atoms: Vec::new(),
        bonds: Vec::new(),
    };
    for node in children(group) {
        match node.tag_name().name() {
            "Atom" => {
                check(node, "Atom", &["ID"])?;
                let c = children(node);
                if c.len() != 4 {
                    return Err(err("unsupported atom content"));
                }
                let symbol = value(c[3], "Element")?;
                let element = Element::from_symbol(symbol).ok_or_else(|| err("unknown element"))?;
                record.atoms.push(CrkAtom {
                    id: attr(node, "ID")?,
                    atomic_number: element.atomic_number(),
                    position: [
                        number(value(c[0], "X")?)?,
                        number(value(c[1], "Y")?)?,
                        number(value(c[2], "Z")?)?,
                    ],
                });
                if record.atoms.len() > 100_000 {
                    return Err(err("atom limit exceeded"));
                }
            }
            "Bond" => {
                check(node, "Bond", &[])?;
                let c = children(node);
                if c.len() != 4 {
                    return Err(err("unsupported bond content"));
                }
                record.bonds.push(CrkBond {
                    from: number(value(c[0], "From")?)?,
                    to: number(value(c[1], "To")?)?,
                    order: number(value(c[2], "Order")?)?,
                    style: number(value(c[3], "Style")?)?,
                });
                if record.bonds.len() > 500_000 {
                    return Err(err("bond limit exceeded"));
                }
            }
            _ => return Err(err("unsupported group content")),
        }
    }
    record.validate()?;
    Ok(record)
}
/// Write a single-group CRK document, retaining coordinates and bond fields.
pub fn write_crk(record: &CrkRecord) -> Result<String, String> {
    record.validate()?;
    let (kind, tag) = if record.is_3d {
        ("ModelStructure", "Structure3D")
    } else {
        ("DiagramStructure", "Structure2D")
    };
    let mut out = format!(
        "<Property Type=\"{kind}\">\n <{tag}>\n  <Group Charge=\"{}\" Spin=\"{}\">\n",
        record.charge, record.spin
    );
    for a in &record.atoms {
        let symbol = Element::from_atomic_number(a.atomic_number)
            .ok_or_else(|| err("unknown element"))?
            .symbol();
        out.push_str(&format!("   <Atom ID=\"{}\">\n    <X>{:.17e}</X>\n    <Y>{:.17e}</Y>\n    <Z>{:.17e}</Z>\n    <Element>{symbol}</Element>\n   </Atom>\n", a.id, a.position[0], a.position[1], a.position[2]));
    }
    for b in &record.bonds {
        out.push_str(&format!(
            "   <Bond>\n    <From>{}</From>\n    <To>{}</To>\n    <Order>{:.17e}</Order>\n    <Style>{}</Style>\n   </Bond>\n",
            b.from, b.to, b.order, b.style
        ));
    }
    out.push_str(&format!("  </Group>\n </{tag}>\n</Property>\n"));
    if out.len() > 16 * 1024 * 1024 {
        return Err(err("output byte limit exceeded"));
    }
    Ok(out)
}
