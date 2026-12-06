//! Hub reader for InChI files and writers for InChI and InChIKey.
//!
//! Reading uses chematic's own InChI parser, so it works in every build.
//! Writing produces standard IUPAC InChI through the vendored InChI
//! library, which the `native-inchi` feature builds.

use std::fmt::Write as _;

use chematic_core::{AtomIdx, Element, Molecule};

use super::{HubOptions, HubStructure};

/// The parser gives every atom an explicit hydrogen count. Drop the ones
/// the valence rules give anyway, so SMILES out of the hub reads `CCO`
/// rather than `[CH3][CH2][OH]`.
pub(super) fn plain_hydrogens(m: &mut Molecule) {
    let organic = |e: Element| {
        matches!(
            e,
            Element::B
                | Element::C
                | Element::N
                | Element::O
                | Element::P
                | Element::S
                | Element::F
                | Element::CL
                | Element::BR
                | Element::I
        )
    };
    let plain: Vec<AtomIdx> = m
        .atoms()
        .filter(|(i, a)| {
            organic(a.element)
                && a.hydrogen_count == Some(chematic_core::valence::valence_inferred_hcount(m, *i))
        })
        .map(|(i, _)| i)
        .collect();
    for i in plain {
        m.set_hydrogen_count(i, None);
    }
}

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    if id == "inchi" {
        return Some(read_inchi(text));
    }
    super::vasp::read(id, text)
}

/// One structure per `InChI=` line; text after the identifier is its title.
/// `AuxInfo=` and `InChIKey=` lines that tools print alongside are skipped.
fn read_inchi(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let t = line.trim();
        if t.is_empty() || t.starts_with("AuxInfo=") || t.starts_with("InChIKey=") {
            continue;
        }
        let Some(start) = t.find("InChI=") else {
            return Err(format!("line {}: no InChI= identifier", n + 1));
        };
        let rest = &t[start..];
        let (id, title) = rest
            .split_once(char::is_whitespace)
            .map_or((rest, ""), |(a, b)| (a, b.trim()));
        let mut m = chematic_inchi::parse_inchi(id).map_err(|e| format!("line {}: {e}", n + 1))?;
        plain_hydrogens(&mut m);
        out.push(HubStructure::from_molecule(m, None, title.to_string()));
    }
    if out.is_empty() {
        return Err("no InChI= line".into());
    }
    Ok(out)
}

#[cfg(feature = "native-inchi")]
fn identifier(s: &HubStructure, o: &HubOptions, key: bool) -> Result<String, String> {
    let m = super::graph::graph(s, o)?;
    // 3D coordinates go to the library too, as RDKit and Open Babel pass
    // them. Not 2D ones: a molfile can mark a drawn double bond "either",
    // which the graph does not keep, and the drawing would then fix it.
    let inchi = match s.positions.as_deref() {
        Some(p) if !s.two_dimensional && p.len() == m.atom_count() => {
            chematic_inchi::standard_inchi_with_positions(&m, p)
        }
        _ => chematic_inchi::standard_inchi(&m),
    }
    .map_err(|e| e.to_string())?;
    if key {
        chematic_inchi::standard_inchi_key(&inchi).map_err(|e| e.to_string())
    } else {
        Ok(inchi)
    }
}

#[cfg(not(feature = "native-inchi"))]
fn identifier(_: &HubStructure, _: &HubOptions, _: bool) -> Result<String, String> {
    Err("InChI output needs chematic built with the native-inchi feature".into())
}

/// One identifier per structure; InChI lines carry the title after a tab,
/// as Open Babel writes them.
pub(super) fn write(all: &[HubStructure], o: &HubOptions, key: bool) -> Result<String, String> {
    let mut out = String::new();
    for (k, s) in all.iter().enumerate() {
        let id = identifier(s, o, key).map_err(|e| {
            if all.len() > 1 {
                format!("structure {}: {e}", k + 1)
            } else {
                e
            }
        })?;
        out.push_str(&id);
        let title = s.title.lines().next().unwrap_or("").trim();
        if !key && !title.is_empty() {
            out.push('\t');
            out.push_str(title);
        }
        out.push('\n');
    }
    Ok(out)
}

/// Open Babel's `k` format: each structure's InChI and title, and for every
/// structure after the first whether its InChI is the first one's.
pub(super) fn compare(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::new();
    let mut first: Option<(String, &str)> = None;
    for s in all {
        let id = identifier(s, o, false)?;
        let title = s.title.lines().next().unwrap_or("").trim();
        let _ = writeln!(out, "{id} {title}");
        match &first {
            None => first = Some((id, title)),
            Some((id0, title0)) => {
                let verdict = difference(id0, &id);
                let _ = writeln!(out, "Molecules {title0} and {title}  {verdict}");
            }
        }
    }
    Ok(out)
}

/// How two InChIs differ, by the first layer (in InChI order) that does,
/// in Open Babel's words. Isotopic layers count as one.
pub(super) fn difference(a: &str, b: &str) -> &'static str {
    if a == b {
        return "are identical";
    }
    fn layers(inchi: &str) -> (&str, Vec<(char, &str)>) {
        let body = inchi.split_once('/').map_or(inchi, |(_, rest)| rest);
        let (formula, rest) = body.split_once('/').unwrap_or((body, ""));
        let mut out = Vec::new();
        let mut rest = rest;
        while let Some(key) = rest.chars().next() {
            if key == 'i' {
                out.push(('i', rest));
                break;
            }
            let (layer, next) = rest.split_once('/').unwrap_or((rest, ""));
            out.push((key, layer));
            rest = next;
        }
        (formula, out)
    }
    let (fa, la) = layers(a);
    let (fb, lb) = layers(b);
    if fa != fb {
        return "are different";
    }
    fn get<'a>(l: &[(char, &'a str)], k: char) -> Option<&'a str> {
        l.iter().find(|(c, _)| *c == k).map(|(_, v)| *v)
    }
    for (key, words) in [
        ('c', "have different connection tables"),
        ('h', "have different bond orders, or radical character"),
        ('q', "have different charges"),
        ('p', "have different numbers of attached protons"),
        ('b', "have different double bond stereochemistry"),
        ('t', "have different sp3 stereochemistry"),
        ('m', "have different sp3 stereochemistry"),
        ('s', "have different sp3 stereochemistry"),
        ('i', "have different isotopic composition"),
    ] {
        if get(&la, key) != get(&lb, key) {
            return words;
        }
    }
    "are different"
}

/// RInChI 1.00 of each reaction: the standard InChIs of each side, sorted
/// and joined with `!`; the two sides in string order with `/d+` when the
/// reactants come first and `/d-` when the products do; agents last.
pub(super) fn rinchi(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::new();
    for r in super::reaction::reactions(all)? {
        let group = |part: &[&HubStructure]| -> Result<String, String> {
            let mut ids = part
                .iter()
                .map(|s| {
                    identifier(s, o, false).map(|id| id.trim_start_matches("InChI=1S/").to_string())
                })
                .collect::<Result<Vec<_>, _>>()?;
            ids.sort();
            Ok(ids.join("!"))
        };
        let (reactants, agents, products) = (
            group(&r.parts[0])?,
            group(&r.parts[1])?,
            group(&r.parts[2])?,
        );
        let (first, second, direction) = if reactants <= products {
            (reactants, products, '+')
        } else {
            (products, reactants, '-')
        };
        let _ = write!(out, "RInChI=1.00.1S/{first}<>{second}");
        if !agents.is_empty() {
            let _ = write!(out, "<>{agents}");
        }
        let _ = writeln!(out, "/d{direction}");
    }
    Ok(out)
}
