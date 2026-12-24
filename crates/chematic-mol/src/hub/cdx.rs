//! ChemDraw binary CDX. A CDX file is the same object tree as CDXML with
//! binary tags, so the hub translates it to CDXML text and back and reuses
//! the CDXML reader and writer. The text API carries CDX as base64; the
//! byte API ([`crate::hub_read_bytes`], [`crate::hub_write_bytes`]) takes
//! and returns the file's bytes.

use std::fmt::Write as _;

use crate::cml::{parse_xml_attrs, unescape_xml};

const MAGIC: &[u8; 8] = b"VjCD0100";
/// Magic, a reserved word and 16 reserved bytes. The document object is
/// implicit: its properties and children follow, and the file ends with
/// its end tag. (Newer ChemDraw versions write the document's object tag
/// into the last reserved bytes.)
const HEADER_LEN: usize = 28;

const DOCUMENT: u16 = 0x8000;
/// CDX object codes and the CDXML elements they stand for.
const OBJECTS: &[(u16, &str)] = &[
    (DOCUMENT, "CDXML"),
    (0x8001, "page"),
    (0x8002, "group"),
    (0x8003, "fragment"),
    (0x8004, "n"),
    (0x8005, "b"),
    (0x8006, "t"),
];

const CREATION_PROGRAM: u16 = 0x0003;
const POSITION: u16 = 0x0200;
const NODE_TYPE: u16 = 0x0400;
const ELEMENT: u16 = 0x0402;
const ISOTOPE: u16 = 0x0420;
const CHARGE: u16 = 0x0421;
const HYDROGENS: u16 = 0x042b;
const BOND_ORDERING: u16 = 0x0431;
const ELEMENT_LIST: u16 = 0x0403;
const RADICAL: u16 = 0x0422;
const ABNORMAL_VALENCE: u16 = 0x0429;
const GENERIC_NICKNAME: u16 = 0x0433;
const ORDER: u16 = 0x0600;
const DISPLAY: u16 = 0x0601;
const BEGIN: u16 = 0x0604;
const END: u16 = 0x0605;
const TEXT: u16 = 0x0700;

const NODE_TYPES: &[&str] = &[
    "Unspecified",
    "Element",
    "ElementList",
    "ElementListNickname",
    "Nickname",
    "Fragment",
    "Formula",
    "GenericNickname",
    "AnonymousAlternativeGroup",
    "NamedAlternativeGroup",
    "MultiAttachment",
    "VariableAttachment",
    "ExternalConnectionPoint",
    "LinkNode",
];

const DISPLAYS: &[&str] = &[
    "Solid",
    "Dash",
    "Hash",
    "WedgedHashBegin",
    "WedgedHashEnd",
    "Bold",
    "WedgeBegin",
    "WedgeEnd",
    "Wavy",
    "HollowWedgeBegin",
    "HollowWedgeEnd",
    "WavyWedgeBegin",
    "WavyWedgeEnd",
    "Dot",
    "DashDot",
];

/// Bond order bits and their CDXML tokens.
const ORDERS: &[(u16, &str)] = &[
    (0x0001, "1"),
    (0x0002, "2"),
    (0x0004, "3"),
    (0x0008, "4"),
    (0x0010, "5"),
    (0x0020, "6"),
    (0x0040, "0.5"),
    (0x0080, "1.5"),
    (0x0100, "2.5"),
    (0x0200, "3.5"),
    (0x0400, "4.5"),
    (0x0800, "5.5"),
    (0x1000, "dative"),
    (0x2000, "ionic"),
    (0x4000, "hydrogen"),
];

/// Points to CDX coordinate units.
const UNIT: f64 = 65536.0;

fn int(data: &[u8]) -> Option<i64> {
    Some(match data.len() {
        1 => i64::from(data[0] as i8),
        2 => i64::from(i16::from_le_bytes([data[0], data[1]])),
        4 => i64::from(i32::from_le_bytes(data.try_into().ok()?)),
        _ => return None,
    })
}

fn uint(data: &[u8]) -> Option<u64> {
    Some(match data.len() {
        1 => u64::from(data[0]),
        2 => u64::from(u16::from_le_bytes([data[0], data[1]])),
        4 => u64::from(u32::from_le_bytes(data.try_into().ok()?)),
        _ => return None,
    })
}

/// A CDXString: style runs, then Latin-1 text.
fn string(data: &[u8]) -> String {
    let runs = data
        .get(..2)
        .map_or(0, |r| usize::from(u16::from_le_bytes([r[0], r[1]])));
    data.get(2 + runs * 10..)
        .unwrap_or_default()
        .iter()
        .map(|&c| char::from(c))
        .filter(|&c| c != '\r')
        .collect()
}

/// A CDXElementList: an INT16 count (negative for a "not" list), then that
/// many UINT16 atomic numbers, as the CDXML `ElementList` text.
fn element_list(data: &[u8]) -> Option<String> {
    let count = i16::from_le_bytes([*data.first()?, *data.get(1)?]);
    let numbers = data.get(2..2 + 2 * usize::from(count.unsigned_abs()))?;
    let mut out = String::from(if count < 0 { "NOT" } else { "" });
    for pair in numbers.chunks_exact(2) {
        let _ = write!(out, " {}", u16::from_le_bytes([pair[0], pair[1]]));
    }
    Some(out.trim_start().to_string())
}

/// The inverse of [`element_list`].
fn cdx_element_list(text: &str) -> Option<Vec<u8>> {
    let mut words = text.split_whitespace().peekable();
    let negated = words.next_if_eq(&"NOT").is_some();
    let numbers = words
        .map(|w| w.parse::<u16>())
        .collect::<Result<Vec<_>, _>>()
        .ok()?;
    let count = i16::try_from(numbers.len()).ok()?;
    let mut out = (if negated { -count } else { count })
        .to_le_bytes()
        .to_vec();
    out.extend(numbers.into_iter().flat_map(u16::to_le_bytes));
    Some(out)
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// The CDXML attribute (or `<s>` text, as key "") one property stands for.
fn attribute(object: u16, tag: u16, data: &[u8]) -> Option<(&'static str, String)> {
    let named = |names: &[&'static str]| {
        uint(data).and_then(|v| names.get(usize::try_from(v).ok()?).map(|n| n.to_string()))
    };
    Some(match (object, tag) {
        (0x8004 | 0x8006, POSITION) if data.len() >= 8 => {
            let y = f64::from(i32::from_le_bytes(data[..4].try_into().ok()?)) / UNIT;
            let x = f64::from(i32::from_le_bytes(data[4..8].try_into().ok()?)) / UNIT;
            ("p", format!("{x} {y}"))
        }
        (0x8004, NODE_TYPE) => ("NodeType", named(NODE_TYPES)?),
        (0x8004, ELEMENT) => ("Element", uint(data)?.to_string()),
        (0x8004, ELEMENT_LIST) => ("ElementList", element_list(data)?),
        (0x8004, RADICAL) => {
            const NAMES: &[&str] = &["None", "Singlet", "Doublet", "Triplet"];
            ("Radical", named(NAMES)?)
        }
        // Implied boolean: present means yes, a zero byte means no.
        (0x8004, ABNORMAL_VALENCE) => (
            "AbnormalValence",
            if data.first() == Some(&0) {
                "no"
            } else {
                "yes"
            }
            .into(),
        ),
        (0x8004, ISOTOPE) => ("Isotope", int(data)?.to_string()),
        (0x8004, CHARGE) => ("Charge", int(data)?.to_string()),
        (0x8004, HYDROGENS) => ("NumHydrogens", uint(data)?.to_string()),
        (0x8004, GENERIC_NICKNAME) => ("GenericNickname", escape(&string(data))),
        (0x8004, BOND_ORDERING) => {
            let ids: Vec<String> = data
                .as_chunks::<4>()
                .0
                .iter()
                .map(|c| u32::from_le_bytes(*c).to_string())
                .collect();
            ("BondOrdering", ids.join(" "))
        }
        (0x8005, ORDER) => {
            let bits = uint(data)?;
            if bits == 0xFFFF {
                ("Order", "any".into())
            } else {
                let tokens: Vec<&str> = ORDERS
                    .iter()
                    .filter(|(bit, _)| bits & u64::from(*bit) != 0)
                    .map(|(_, t)| *t)
                    .collect();
                ("Order", tokens.join(" "))
            }
        }
        (0x8005, DISPLAY) => ("Display", named(DISPLAYS)?),
        (0x8005, BEGIN) => ("B", uint(data)?.to_string()),
        (0x8005, END) => ("E", uint(data)?.to_string()),
        (0x8006, TEXT) => ("", escape(&string(data))),
        _ => return None,
    })
}

struct Open {
    /// CDXML element name; empty for a skipped object.
    name: &'static str,
    attrs: String,
    text: Option<String>,
    started: bool,
}

/// Start tag of the innermost open element, once its attributes are known.
fn start(out: &mut String, stack: &mut [Open]) {
    if let Some(top) = stack.last_mut().filter(|o| !o.started) {
        top.started = true;
        let _ = write!(out, "<{}{}>", top.name, top.attrs);
        if let Some(text) = &top.text {
            let _ = write!(out, "<s>{text}</s>");
        }
        out.push('\n');
    }
}

/// CDX bytes as CDXML text: pages, groups, fragments, nodes, bonds and
/// text; other objects (graphics, arrows, reaction steps) are left out.
pub(crate) fn to_cdxml(b: &[u8]) -> Result<String, String> {
    if b.len() < HEADER_LEN || &b[..8] != MAGIC {
        return Err("not a ChemDraw CDX file (no VjCD0100 header)".into());
    }
    let short = || "CDX: file ends inside an object".to_string();
    let mut out = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    let mut stack = vec![Open {
        name: "CDXML",
        attrs: String::new(),
        text: None,
        started: false,
    }];
    // Depth of the innermost skipped object; its children are skipped too.
    let mut skip: Option<usize> = None;
    let mut i = HEADER_LEN;
    while let (Some(top), true) = (stack.last_mut(), i + 2 <= b.len()) {
        let tag = u16::from_le_bytes([b[i], b[i + 1]]);
        i += 2;
        if tag == 0 {
            if skip.is_none() {
                start(&mut out, &mut stack);
                let _ = writeln!(out, "</{}>", stack[stack.len() - 1].name);
            }
            stack.pop();
            if skip == Some(stack.len()) {
                skip = None;
            }
            continue;
        }
        if tag & 0x8000 != 0 {
            let id = b.get(i..i + 4).ok_or_else(short)?;
            let id = u32::from_le_bytes([id[0], id[1], id[2], id[3]]);
            i += 4;
            let name = OBJECTS.iter().find(|(c, _)| *c == tag).map(|(_, n)| *n);
            if skip.is_none() {
                start(&mut out, &mut stack);
                if name.is_none() {
                    skip = Some(stack.len());
                }
            }
            stack.push(Open {
                name: name.unwrap_or_default(),
                attrs: format!(" id=\"{id}\""),
                text: None,
                started: skip.is_some(),
            });
            continue;
        }
        let len = b.get(i..i + 2).ok_or_else(short)?;
        let len = usize::from(u16::from_le_bytes([len[0], len[1]]));
        i += 2;
        let len = if len == 0xFFFF {
            let n = b.get(i..i + 4).ok_or_else(short)?;
            i += 4;
            u32::from_le_bytes([n[0], n[1], n[2], n[3]]) as usize
        } else {
            len
        };
        let data = b.get(i..i.saturating_add(len)).ok_or_else(short)?;
        i += len;
        // Properties after an object's children, and those of skipped
        // objects, are not part of its start tag.
        if top.started {
            continue;
        }
        let object = OBJECTS
            .iter()
            .find(|(_, n)| *n == top.name)
            .map_or(0, |(c, _)| *c);
        match attribute(object, tag, data) {
            Some(("", text)) => top.text = Some(text),
            Some((key, value)) => {
                let _ = write!(top.attrs, " {key}=\"{value}\"");
            }
            None => {}
        }
    }
    if !stack.is_empty() {
        return Err(short());
    }
    Ok(out)
}

fn put_property(out: &mut Vec<u8>, tag: u16, data: &[u8]) {
    out.extend_from_slice(&tag.to_le_bytes());
    if let Some(len) = u16::try_from(data.len()).ok().filter(|&l| l < 0xFFFF) {
        out.extend_from_slice(&len.to_le_bytes());
        out.extend_from_slice(data);
        return;
    }
    out.extend_from_slice(&0xFFFFu16.to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    out.extend_from_slice(data);
}

/// A CDXString with no style runs, Latin-1 (other characters become `?`).
fn cdx_string(s: &str) -> Vec<u8> {
    let mut v = vec![0, 0];
    v.extend(
        s.chars()
            .map(|c| u8::try_from(u32::from(c)).unwrap_or(b'?')),
    );
    v
}

/// Properties of one CDXML start tag.
fn properties(
    object: u16,
    attrs: &std::collections::HashMap<String, String>,
) -> Vec<(u16, Vec<u8>)> {
    let mut v = Vec::new();
    let num = |k: &str| attrs.get(k).and_then(|s| s.trim().parse::<f64>().ok());
    let id_of = |k: &str| attrs.get(k).and_then(|s| s.trim().parse::<u32>().ok());
    match object {
        0x8004 => {
            if let Some(p) = attrs.get("p") {
                let f: Vec<f64> = p
                    .split_whitespace()
                    .filter_map(|x| x.parse().ok())
                    .collect();
                if f.len() >= 2 {
                    let unit = |x: f64| ((x * UNIT).round() as i32).to_le_bytes();
                    v.push((POSITION, [unit(f[1]), unit(f[0])].concat()));
                }
            }
            if let Some(k) = attrs
                .get("NodeType")
                .and_then(|t| NODE_TYPES.iter().position(|n| n == t))
            {
                v.push((NODE_TYPE, (k as u16).to_le_bytes().to_vec()));
            }
            if let Some(e) = num("Element") {
                v.push((ELEMENT, (e as u16).to_le_bytes().to_vec()));
            }
            if let Some(list) = attrs.get("ElementList").and_then(|l| cdx_element_list(l)) {
                v.push((ELEMENT_LIST, list));
            }
            if let Some(n) = num("Isotope") {
                v.push((ISOTOPE, (n as i16).to_le_bytes().to_vec()));
            }
            if let Some(c) = num("Charge") {
                v.push((CHARGE, vec![(c as i8) as u8]));
            }
            if let Some(h) = num("NumHydrogens") {
                v.push((HYDROGENS, (h as u16).to_le_bytes().to_vec()));
            }
            if let Some(g) = attrs.get("GenericNickname") {
                v.push((GENERIC_NICKNAME, cdx_string(&unescape_xml(g))));
            }
        }
        0x8005 => {
            let order = attrs.get("Order").map_or("1", String::as_str);
            let bits = if order.trim() == "any" {
                0xFFFF
            } else {
                order
                    .split_whitespace()
                    .filter_map(|t| ORDERS.iter().find(|(_, o)| *o == t))
                    .fold(0u16, |a, (bit, _)| a | bit)
            };
            v.push((ORDER, bits.to_le_bytes().to_vec()));
            if let Some(k) = attrs
                .get("Display")
                .and_then(|d| DISPLAYS.iter().position(|n| n == d))
            {
                v.push((DISPLAY, (k as u16).to_le_bytes().to_vec()));
            }
            for (key, tag) in [("B", BEGIN), ("E", END)] {
                if let Some(id) = id_of(key) {
                    v.push((tag, id.to_le_bytes().to_vec()));
                }
            }
        }
        _ => {}
    }
    v
}

/// CDXML text as CDX bytes (pages, groups, fragments, nodes, bonds, text).
pub(crate) fn from_cdxml(text: &str) -> Result<Vec<u8>, String> {
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&[4, 3, 2, 1]);
    out.extend_from_slice(&[0; 10]);
    out.extend_from_slice(&DOCUMENT.to_le_bytes());
    out.extend_from_slice(&[0; 4]);
    // Ids taken by the file; objects without one get ids above them.
    let mut next = 1 + text
        .match_indices(" id=\"")
        .filter_map(|(k, _)| text[k + 5..].split('"').next()?.parse::<u32>().ok())
        .max()
        .unwrap_or(0);
    let mut open: Vec<Option<u16>> = Vec::new();
    let mut in_string = false;
    let mut at = 0;
    while let Some(k) = text[at..].find('<') {
        let i = at + k;
        if in_string {
            let content = unescape_xml(&text[at..i]);
            if !content.is_empty() && open.last() == Some(&Some(0x8006)) {
                put_property(&mut out, TEXT, &cdx_string(&content));
            }
        }
        let len = text[i..].find('>').ok_or("CDXML: a tag is not closed")?;
        let tag = &text[i..=i + len];
        at = i + len + 1;
        if tag.starts_with("<?") || tag.starts_with("<!") {
            continue;
        }
        let name = tag
            .trim_start_matches(['<', '/'])
            .split(|c: char| c.is_whitespace() || c == '>' || c == '/')
            .next()
            .unwrap_or("");
        if name == "s" {
            in_string = !tag.starts_with("</") && !tag.ends_with("/>");
            continue;
        }
        if tag.starts_with("</") {
            if let Some(Some(_)) = open.pop() {
                out.extend_from_slice(&0u16.to_le_bytes());
            }
            continue;
        }
        let code = OBJECTS.iter().find(|(_, n)| *n == name).map(|(c, _)| *c);
        // Only the known elements become objects; others are dropped with
        // their content.
        if code.is_none() || open.contains(&None) {
            if !tag.ends_with("/>") {
                open.push(None);
            }
            continue;
        }
        let code = code.unwrap_or_default();
        if code == DOCUMENT {
            // The header holds the document's object tag. ChemDraw's own
            // reader finds no structure in a document with no property, so
            // name the creating program.
            put_property(&mut out, CREATION_PROGRAM, &cdx_string("chematic"));
            if !tag.ends_with("/>") {
                open.push(Some(code));
            }
            continue;
        }
        let attrs = parse_xml_attrs(tag);
        let id = attrs
            .get("id")
            .and_then(|s| s.trim().parse::<u32>().ok())
            .unwrap_or_else(|| {
                next += 1;
                next - 1
            });
        out.extend_from_slice(&code.to_le_bytes());
        out.extend_from_slice(&id.to_le_bytes());
        for (tag, data) in properties(code, &attrs) {
            put_property(&mut out, tag, &data);
        }
        if tag.ends_with("/>") {
            out.extend_from_slice(&0u16.to_le_bytes());
        } else {
            open.push(Some(code));
        }
    }
    if open.iter().any(Option::is_some) {
        return Err("CDXML: an element is not closed".into());
    }
    Ok(out)
}

/// The text API's CDX: base64 of the file.
pub(super) fn read_base64(text: &str) -> Result<Vec<super::HubStructure>, String> {
    super::read::cdxml(&to_cdxml(&base64_decode(text)?)?)
}

const B64: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

/// Standard base64 with padding, 76 characters a line.
pub(crate) fn base64_encode(b: &[u8]) -> String {
    let mut s = String::with_capacity(b.len() * 4 / 3 + 4);
    for (n, c) in b.chunks(3).enumerate() {
        if n > 0 && n % 19 == 0 {
            s.push('\n');
        }
        let v = u32::from(c[0]) << 16
            | u32::from(*c.get(1).unwrap_or(&0)) << 8
            | u32::from(*c.get(2).unwrap_or(&0));
        for k in 0..4 {
            if k <= c.len() {
                s.push(char::from(B64[(v >> (18 - 6 * k) & 63) as usize]));
            } else {
                s.push('=');
            }
        }
    }
    s.push('\n');
    s
}

pub(crate) fn base64_decode(s: &str) -> Result<Vec<u8>, String> {
    let mut out = Vec::with_capacity(s.len() * 3 / 4);
    let (mut acc, mut bits) = (0u32, 0u32);
    for c in s.bytes().filter(|c| !c.is_ascii_whitespace()) {
        if c == b'=' {
            break;
        }
        let v = B64
            .iter()
            .position(|&x| x == c)
            .ok_or("CDX text input must be base64 (use the byte API for raw files)")?;
        acc = acc << 6 | v as u32;
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            out.push((acc >> bits) as u8);
            acc &= (1 << bits) - 1;
        }
    }
    Ok(out)
}
