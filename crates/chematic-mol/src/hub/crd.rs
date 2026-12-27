//! Hub reader and writer for CHARMM CARD coordinates (`crd`, `cor`), in the
//! standard and extended (`EXT`) forms.

use std::fmt::Write as _;

use chematic_core::Element;

use super::graph::{elements, positions};
use super::read::element_from_label;
use super::write_more::first_line;
use super::{HubOptions, HubResidueAtom, HubStructure};

/// `None` when `id` is not this format.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    (id == "crd").then(|| read_crd(text))
}

/// Ions whose CHARMM names are not their element symbol.
fn element(name: &str) -> Option<Element> {
    let symbol = match name {
        "SOD" => "Na",
        "POT" => "K",
        "CLA" => "Cl",
        "CAL" => "Ca",
        "MG" => "Mg",
        "ZN" | "ZNC" => "Zn",
        "CES" => "Cs",
        "BAR" => "Ba",
        "LIT" => "Li",
        "RUB" => "Rb",
        _ => "",
    };
    if !symbol.is_empty() {
        return Element::from_symbol(symbol);
    }
    let letters = name.trim_matches(|c: char| !c.is_ascii_alphabetic());
    // A two-letter symbol such as `TI` when the first letter alone is none.
    element_from_label(letters).or_else(|| {
        let mut chars = letters.chars();
        let two: String = [chars.next()?, chars.next()?.to_ascii_lowercase()]
            .iter()
            .collect();
        Element::from_symbol(&two)
    })
}

struct Line {
    residue_number: i32,
    residue: String,
    name: String,
    position: [f64; 3],
    segment: String,
}

fn atom_line(line: &str, extended: bool) -> Option<Line> {
    let mut f: Vec<&str> = line.split_whitespace().collect();
    // Fields that touch (large coordinates) are cut by their columns.
    if f.len() < 10 {
        let widths: &[usize] = if extended {
            &[10, 10, 10, 10, 20, 20, 20, 10, 10, 20]
        } else {
            &[5, 5, 5, 5, 10, 10, 10, 5, 5, 10]
        };
        let mut at = 0;
        f = widths
            .iter()
            .map(|&w| {
                let end = (at + w).min(line.len());
                let field = line.get(at.min(end)..end).unwrap_or("").trim();
                at += w;
                field
            })
            .collect();
    }
    let xyz = [f[4], f[5], f[6]].map(|v| v.parse::<f64>().ok().filter(|v| v.is_finite()));
    Some(Line {
        residue_number: f[8].parse().or_else(|_| f[1].parse()).ok()?,
        residue: f[2].to_string(),
        name: (!f[3].is_empty()).then(|| f[3].to_string())?,
        position: [xyz[0]?, xyz[1]?, xyz[2]?],
        segment: f[7].to_string(),
    })
}

fn read_crd(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut lines = text.lines();
    let mut title = Vec::new();
    let mut header = None;
    for l in lines.by_ref() {
        match l.trim().strip_prefix('*') {
            Some(t) => title.push(t.trim()),
            None if l.trim().is_empty() => {}
            None => {
                header = Some(l);
                break;
            }
        }
    }
    let header = header.ok_or("crd: no atom count")?;
    let mut words = header.split_whitespace();
    let count: usize = words
        .next()
        .and_then(|w| w.parse().ok())
        .ok_or("crd: bad atom count")?;
    let extended = words.any(|w| w.eq_ignore_ascii_case("EXT"));
    let mut found = Vec::new();
    for l in lines.filter(|l| !l.trim().is_empty()).take(count) {
        let line = atom_line(l, extended).ok_or_else(|| format!("crd: bad atom line {l:?}"))?;
        found.push(line);
    }
    if found.len() != count || count == 0 {
        return Err(format!(
            "crd: {count} atoms declared, {} found",
            found.len()
        ));
    }
    let atoms = found
        .iter()
        .map(|l| element(&l.name).ok_or_else(|| format!("crd: no element for atom {:?}", l.name)))
        .collect::<Result<Vec<_>, _>>()?;
    let residues = found
        .iter()
        .zip(&atoms)
        .map(|(l, &e)| HubResidueAtom {
            atom_name: super::read_more::pdb_atom_name(&l.name, e),
            residue_name: l.residue.clone(),
            residue_number: l.residue_number,
            chain: l.segment.clone(),
            hetero: false,
        })
        .collect();
    let title: Vec<&str> = title.into_iter().filter(|t| !t.is_empty()).collect();
    let mut s = HubStructure::from_atoms(
        &atoms,
        found.iter().map(|l| l.position).collect(),
        title.join(" "),
    );
    s.implicit_hydrogens = true;
    s.residues = Some(residues);
    Ok(vec![s])
}

/// Atom name, residue name, residue number and segment of atom `i`.
fn labels(s: &HubStructure, i: usize, e: Element, n: usize) -> (String, String, i32, String) {
    if let Some(r) = s.residues.as_ref().and_then(|r| r.get(i)) {
        let clean = |t: &str, or: &str| {
            let t: String = t.split_whitespace().collect();
            if t.is_empty() { or.to_string() } else { t }
        };
        return (
            clean(&r.atom_name, e.symbol()),
            clean(&r.residue_name, "UNK"),
            r.residue_number,
            clean(&r.chain, "MAIN"),
        );
    }
    (
        format!("{}{n}", e.symbol().to_ascii_uppercase()),
        "LIG".into(),
        1,
        "MAIN".into(),
    )
}

pub(super) fn write(s: &HubStructure, _o: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let atoms = elements(s)?;
    let mut counts = std::collections::HashMap::new();
    let rows: Vec<_> = atoms
        .iter()
        .enumerate()
        .map(|(i, &e)| {
            let n = counts.entry(e.atomic_number()).or_insert(0usize);
            *n += 1;
            labels(s, i, e, *n)
        })
        .collect();
    let extended = atoms.len() > 99_999
        || rows.iter().any(|(name, res, num, seg)| {
            name.len() > 4 || res.len() > 4 || seg.len() > 4 || *num > 9999
        });
    let mut out = format!("* {}\n*\n", first_line(&s.title));
    if extended {
        let _ = writeln!(out, "{:>10}  EXT", atoms.len());
    } else {
        let _ = writeln!(out, "{:>5}", atoms.len());
    }
    for (i, ((name, residue, number, segment), q)) in rows.iter().zip(p).enumerate() {
        let [x, y, z] = *q;
        if extended {
            let _ = writeln!(
                out,
                "{:>10}{number:>10}  {residue:<8}  {name:<8}{x:>20.10}{y:>20.10}{z:>20.10}  \
                 {segment:<8}  {number:<8}{:>20.10}",
                i + 1,
                0.0
            );
        } else {
            let _ = writeln!(
                out,
                "{:>5}{number:>5} {residue:<4} {name:<4}{x:>10.5}{y:>10.5}{z:>10.5} \
                 {segment:<4} {number:<4}{:>10.5}",
                i + 1,
                0.0
            );
        }
    }
    Ok(out)
}
