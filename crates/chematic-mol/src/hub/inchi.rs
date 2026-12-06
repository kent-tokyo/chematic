//! Hub reader for InChI files and writers for InChI and InChIKey.
//!
//! Reading uses chematic's own InChI parser, so it works in every build.
//! Writing produces standard IUPAC InChI through the vendored InChI
//! library, which the `native-inchi` feature builds.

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
