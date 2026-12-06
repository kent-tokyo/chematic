//! CML reactions (`cmlr`): a `<reaction>` with `<reactantList>`,
//! `<productList>` and `<spectatorList>`, whose molecules are either inline
//! or references (`<molecule ref="m0"/>`) to a `<moleculeList>`, as Open
//! Babel writes them. Components travel through the hub tagged as in
//! [`super::reaction`].

use std::collections::HashMap;
use std::fmt::Write as _;

use super::{HubOptions, HubStructure};

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    match id {
        "cmlr" => Some(read_cmlr(text)),
        "cdx" => Some(super::cdx::read_base64(text)),
        _ => super::simple::read(id, text),
    }
}

/// The value of attribute `key` in the start tag `tag`.
fn attr<'a>(tag: &'a str, key: &str) -> Option<&'a str> {
    let mut rest = tag;
    while let Some(i) = rest.find(key) {
        let before = rest[..i].chars().last();
        let after = rest[i + key.len()..].trim_start();
        rest = &rest[i + key.len()..];
        let Some(value) = after.strip_prefix('=') else {
            continue;
        };
        if !before.is_some_and(char::is_whitespace) {
            continue;
        }
        let value = value.trim_start();
        let quote = value.chars().next()?;
        if quote != '"' && quote != '\'' {
            return None;
        }
        return value[1..].split(quote).next();
    }
    None
}

/// Local name of a tag without `<`, `</` or a namespace prefix.
fn local(tag: &str) -> &str {
    let n = tag
        .trim_start_matches('<')
        .trim_start_matches('/')
        .split(|c: char| c.is_whitespace() || c == '>' || c == '/')
        .next()
        .unwrap_or("");
    n.rsplit(':').next().unwrap_or(n)
}

enum Use<'a> {
    Inline(&'a str),
    Ref(&'a str),
}

struct Component<'a> {
    reaction: usize,
    role: &'static str,
    molecule: Use<'a>,
}

struct Scan<'a> {
    titles: Vec<String>,
    defined: HashMap<&'a str, &'a str>,
    components: Vec<Component<'a>>,
}

/// Role of a list or item element, if it is one.
fn role_of(name: &str) -> Option<&'static str> {
    Some(match name {
        "reactant" | "reactantList" => "reactant",
        "product" | "productList" => "product",
        "spectator" | "spectatorList" | "agent" | "agentList" | "substance" | "substanceList" => {
            "agent"
        }
        _ => return None,
    })
}

/// Reactions, their components and the molecules defined by `id`.
fn scan(text: &str) -> Scan<'_> {
    let mut s = Scan {
        titles: Vec::new(),
        defined: HashMap::new(),
        components: Vec::new(),
    };
    let (mut at, mut depth, mut start) = (0usize, 0usize, 0usize);
    let (mut in_reaction, mut role): (bool, Option<&'static str>) = (false, None);
    let mut open_id: Option<&str> = None;
    while let Some(k) = text[at..].find('<') {
        let i = at + k;
        let Some(len) = text[i..].find('>') else {
            break;
        };
        let tag = &text[i..=i + len];
        at = i + len + 1;
        if tag.starts_with("<?") || tag.starts_with("<!") {
            continue;
        }
        let closing = tag.starts_with("</");
        let selfclosing = tag.ends_with("/>");
        let name = local(tag);
        if name == "molecule" {
            if closing {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    let block = &text[start..at];
                    if let Some(id) = open_id.take() {
                        s.defined.insert(id, block);
                    }
                    if let (true, Some(r)) = (in_reaction, role) {
                        s.components.push(Component {
                            reaction: s.titles.len(),
                            role: r,
                            molecule: Use::Inline(block),
                        });
                    }
                }
            } else if depth == 0 && selfclosing {
                if let (true, Some(r), Some(id)) = (in_reaction, role, attr(tag, "ref")) {
                    s.components.push(Component {
                        reaction: s.titles.len(),
                        role: r,
                        molecule: Use::Ref(id),
                    });
                }
            } else if !selfclosing {
                if depth == 0 {
                    start = i;
                    open_id = attr(tag, "id");
                }
                depth += 1;
            }
            continue;
        }
        if depth > 0 {
            continue;
        }
        match name {
            "reaction" if closing => in_reaction = false,
            "reaction" => {
                in_reaction = !selfclosing;
                role = None;
                let title = attr(tag, "title").or_else(|| attr(tag, "id")).unwrap_or("");
                s.titles.push(title.to_string());
            }
            _ => {
                if let Some(r) = role_of(name) {
                    role = if closing { None } else { Some(r) };
                }
            }
        }
    }
    s
}

/// One `<molecule>` element as a hub structure.
fn molecule(block: &str) -> Result<HubStructure, String> {
    let doc = format!("<cml xmlns=\"http://www.xml-cml.org/schema\">{block}</cml>");
    let mut v = super::read::cml(&doc)?;
    if v.len() != 1 {
        return Err("CML reaction: a component holds no single molecule".into());
    }
    Ok(v.remove(0))
}

fn read_cmlr(text: &str) -> Result<Vec<HubStructure>, String> {
    let s = scan(text);
    if s.components.is_empty() {
        return Err("CML reaction: no reactant or product".into());
    }
    let mut out = Vec::new();
    for c in &s.components {
        let block = match c.molecule {
            Use::Inline(b) => b,
            Use::Ref(id) => s
                .defined
                .get(id)
                .copied()
                .ok_or_else(|| format!("CML reaction: no molecule with id {id:?}"))?,
        };
        let title = &s.titles[c.reaction - 1];
        out.push(super::reaction::tag(
            molecule(block)?,
            c.reaction,
            c.role,
            title,
        ));
    }
    Ok(out)
}

/// Whether `s` can be an XML ID (an NCName).
fn ncname(s: &str) -> bool {
    let mut chars = s.chars();
    chars
        .next()
        .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.'))
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// Every reaction in one CML document: the molecules in a
/// `<moleculeList>`, the reactions referring to them by id.
pub(super) fn write(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let rs = super::reaction::reactions(all)?;
    let mut molecules = String::new();
    let mut reactions = String::new();
    let mut k = 0usize;
    for (n, r) in rs.iter().enumerate() {
        // Open Babel takes the id for the title: a title that can be one
        // is written as the id, any other as a `title` attribute.
        reactions.push_str("  <reaction");
        if ncname(r.title) {
            let _ = write!(reactions, " id=\"{}\"", r.title);
        } else if !r.title.is_empty() {
            let _ = write!(
                reactions,
                " id=\"r{}\" title=\"{}\"",
                n + 1,
                escape(r.title)
            );
        }
        reactions.push_str(">\n");
        for (part, (list, item)) in r.parts.iter().zip([
            ("reactantList", "reactant"),
            ("spectatorList", "spectator"),
            ("productList", "product"),
        ]) {
            if part.is_empty() {
                continue;
            }
            let _ = writeln!(reactions, "   <{list}>");
            for s in part {
                let mut plain = (*s).clone();
                plain.properties.clear();
                let cml = super::write::write("cml", std::slice::from_ref(&plain), o)?;
                let body = cml.split_once("?>").map_or(cml.as_str(), |(_, b)| b);
                let body = body.trim().replacen(
                    "<molecule xmlns=\"http://www.xml-cml.org/schema\"",
                    &format!("<molecule id=\"m{k}\""),
                    1,
                );
                let _ = writeln!(molecules, "{body}");
                let _ = writeln!(
                    reactions,
                    "    <{item}>\n     <molecule ref=\"m{k}\"/>\n    </{item}>"
                );
                k += 1;
            }
            let _ = writeln!(reactions, "   </{list}>");
        }
        reactions.push_str("  </reaction>\n");
    }
    Ok(format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<cml xmlns=\"http://www.xml-cml.org/schema\">\n<moleculeList>\n{molecules}</moleculeList>\n<reactionList>\n{reactions}</reactionList>\n</cml>\n"
    ))
}
