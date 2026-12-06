//! Text reports written from structures: fingerprints as chemfp's FPS
//! (`fps`), Open Babel's similarity listing (`fpt`) and its per-atom
//! molecule report (`molreport`).

use std::fmt::Write as _;

use chematic_core::{AtomIdx, BondOrder, Element, Molecule};
use chematic_fp::{FpsHeader, FpsWriter, RdkitMorganConfig, rdkit_morgan_bitvec};

use super::graph::graph;
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

/// chemfp's type string for RDKit's Morgan fingerprint at these settings.
const MORGAN_TYPE: &str =
    "RDKit-Morgan/1 radius=2 fpSize=2048 useFeatures=0 useChirality=0 useBondTypes=1";

/// `None` when `id` is not one of these formats.
pub(super) fn write(
    id: &str,
    all: &[HubStructure],
    o: &HubOptions,
) -> Option<Result<String, String>> {
    Some(match id {
        "fps" => fps(all, o),
        "fpt" => fpt(all, o),
        "molreport" => all.iter().map(|s| molreport(s, o)).collect(),
        _ => return None,
    })
}

/// The structure's title, or `fallback` when it has none.
fn title(s: &HubStructure, fallback: usize) -> String {
    let t = first_line(&s.title);
    if t.is_empty() {
        format!("mol{fallback}")
    } else {
        t.to_string()
    }
}

/// RDKit's Morgan bits (radius 2, 2048 bits), bit-exact.
fn morgan(s: &HubStructure, o: &HubOptions) -> Result<chematic_fp::BitVecN, String> {
    let m = graph(s, o)?;
    rdkit_morgan_bitvec(&m, &RdkitMorganConfig::default()).map_err(|e| e.to_string())
}

fn fps(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut header = FpsHeader::new(2048).with_type(MORGAN_TYPE);
    header.extra.push("FPS1".into());
    let header = header.with_software(concat!("chematic/", env!("CARGO_PKG_VERSION")));
    let mut out = Vec::new();
    let mut w = FpsWriter::new(&mut out, &header).map_err(|e| e.to_string())?;
    for (k, s) in all.iter().enumerate() {
        // FPS identifiers end at a tab or newline.
        let id = title(s, k + 1).replace('\t', " ");
        w.write_record(&id, &morgan(s, o)?)
            .map_err(|e| e.to_string())?;
    }
    String::from_utf8(out).map_err(|e| e.to_string())
}

/// Tanimoto similarity of every structure to the first, as Open Babel
/// lists it, on RDKit's Morgan bits.
fn fpt(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::new();
    let mut first: Option<(String, chematic_fp::BitVecN)> = None;
    for (k, s) in all.iter().enumerate() {
        let (name, fp) = (title(s, k + 1), morgan(s, o)?);
        match &first {
            None => {
                let _ = writeln!(out, ">{name}");
                first = Some((name, fp));
            }
            Some((reference, rfp)) => {
                let t = rfp.tanimoto(&fp);
                let _ = writeln!(out, ">{name}   Tanimoto from {reference} = {t:.6}");
            }
        }
    }
    Ok(out)
}

/// Open Babel's hybridization number: 1 sp, 2 sp2, 3 sp3, 0 otherwise.
fn hybridization(code: u8) -> u8 {
    if (1..=3).contains(&code) { code } else { 0 }
}

/// Open Babel's atom type name: the SYBYL type without its dot
/// (`C.ar` -> `Car`, `N.pl3` -> `Npl`), refined for the functional groups
/// Open Babel names on their own (carboxylic acids, nitro and guanidine
/// nitrogens, sulfones, phosphates, charged atoms).
fn ob_type(m: &Molecule, a: AtomIdx, in_ring: &[bool]) -> String {
    let atom = m.atom(a);
    let group = match atom.element {
        Element::C => carbon(m, a),
        Element::N if !atom.aromatic => nitrogen(m, a, in_ring),
        Element::O => oxygen(m, a),
        Element::P => phosphorus(m, a),
        Element::S => Some(sulfur(m, a)),
        _ => None,
    };
    if let Some(t) = group {
        return t.into();
    }
    let t = super::mol2_out::sybyl_type(m, a);
    match t.as_str() {
        "N.pl3" => "Npl".into(),
        "C.cat" => "C+".into(),
        _ => t.replace('.', ""),
    }
}

/// Neighbours of `a` with their bond orders.
fn around(m: &Molecule, a: AtomIdx) -> impl Iterator<Item = (AtomIdx, BondOrder)> + '_ {
    m.neighbors(a).map(|(n, b)| (n, m.bond(b).order))
}

/// Single bonds, including the directional ones of SMILES `/` and `\\`.
fn is_single(o: BondOrder) -> bool {
    matches!(o, BondOrder::Single | BondOrder::Up | BondOrder::Down)
}

/// Oxygen neighbours of `a` with no other neighbour.
fn terminal_o(m: &Molecule, a: AtomIdx) -> usize {
    around(m, a)
        .filter(|&(n, _)| m.atom(n).element == Element::O && m.degree(n) == 1)
        .count()
}

/// A neighbour of element `e` on a double bond.
fn double_to(m: &Molecule, a: AtomIdx, e: Element) -> bool {
    around(m, a).any(|(n, o)| o == BondOrder::Double && m.atom(n).element == e)
}

fn carbon(m: &Molecule, a: AtomIdx) -> Option<&'static str> {
    let atom = m.atom(a);
    match atom.charge {
        1.. => Some("C+"),
        ..=-1 => Some("C-"),
        _ if !atom.aromatic && double_to(m, a, Element::O) && terminal_o(m, a) >= 2 => Some("Cac"),
        // Open Babel types a guanidine carbon as a cation.
        _ if !atom.aromatic
            && double_to(m, a, Element::N)
            && around(m, a)
                .filter(|&(n, _)| m.atom(n).element == Element::N)
                .count()
                == 3 =>
        {
            Some("C+")
        }
        _ => None,
    }
}

fn oxygen(m: &Molecule, a: AtomIdx) -> Option<&'static str> {
    let carboxyl = m.degree(a) == 1
        && around(m, a).any(|(c, _)| {
            m.atom(c).element == Element::C
                && !m.atom(c).aromatic
                && around(m, c).any(|(_, o)| o == BondOrder::Double)
                && terminal_o(m, c) >= 2
        });
    // Open Babel calls an oxygen next to a double bond sp2, except in an
    // ester.
    let conjugated = around(m, a).any(|(x, o)| {
        is_single(o)
            && !m.atom(x).aromatic
            && matches!(m.atom(x).element, Element::C | Element::N | Element::O)
            && around(m, x).any(|(_, o)| o == BondOrder::Double)
    });
    let ester = m.degree(a) == 2
        && around(m, a).any(|(c, _)| {
            m.atom(c).element == Element::C
                && (double_to(m, c, Element::O) || double_to(m, c, Element::S))
        });
    match () {
        _ if carboxyl => Some("O.co2"),
        _ if m.atom(a).charge < 0 => Some("O-"),
        _ if conjugated && !ester => Some("O2"),
        _ => None,
    }
}

/// Nitro, amide, N-oxide and guanidine/amidine nitrogens, the later rule
/// winning as in Open Babel's typer.
fn nitrogen(m: &Molecule, a: AtomIdx, in_ring: &[bool]) -> Option<&'static str> {
    let single = |n: AtomIdx| around(m, n).filter(|&(_, o)| is_single(o));
    if terminal_o(m, a) >= 2 {
        return Some("Ntr");
    }
    let amide = single(a).any(|(c, _)| {
        m.atom(c).element == Element::C
            && !m.atom(c).aromatic
            && (double_to(m, c, Element::O) || double_to(m, c, Element::S))
    });
    if amide {
        return Some("Nam");
    }
    let double = around(m, a).any(|(_, o)| o == BondOrder::Double);
    if !double && single(a).any(|(o, _)| m.atom(o).element == Element::O) {
        return Some("Nox");
    }
    let acyclic_n = |c: AtomIdx| {
        around(m, c)
            .filter(|&(n, _)| m.atom(n).element == Element::N && !in_ring[n.0 as usize])
            .collect::<Vec<_>>()
    };
    let guanidine = around(m, a).any(|(c, _)| {
        if m.atom(c).element != Element::C || m.atom(c).aromatic {
            return false;
        }
        let ns = acyclic_n(c);
        let doubles = ns.iter().filter(|&&(_, o)| o == BondOrder::Double).count();
        let terminal = ns.iter().filter(|&&(n, _)| m.degree(n) == 1).count();
        doubles == 1
            && (ns.len() == 3 && !in_ring[a.0 as usize] || terminal == 2 && m.degree(a) == 1)
    });
    if guanidine {
        return Some("Ng+");
    }
    match (m.atom(a).charge, m.degree(a)) {
        (1.., 4) => Some("N3+"),
        // A sulfonamide nitrogen stays sp3 for Open Babel.
        (0, _)
            if !double
                && around(m, a).any(|(s, _)| {
                    m.atom(s).element == Element::S && double_to(m, s, Element::O)
                })
                && !around(m, a).any(|(x, _)| {
                    m.atom(x).element != Element::S
                        && (m.atom(x).aromatic || around(m, x).any(|(_, o)| o == BondOrder::Double))
                }) =>
        {
            Some("N3")
        }
        _ => None,
    }
}

fn phosphorus(m: &Molecule, a: AtomIdx) -> Option<&'static str> {
    match (m.degree(a), terminal_o(m, a)) {
        (4, 3..) | (3, 2..) => Some("Pac"),
        _ if m.atom(a).charge > 0 && m.degree(a) == 4 => Some("P3+"),
        _ => None,
    }
}

fn sulfur(m: &Molecule, a: AtomIdx) -> &'static str {
    let atom = m.atom(a);
    let double_o = around(m, a)
        .filter(|&(n, o)| o == BondOrder::Double && m.atom(n).element == Element::O)
        .count();
    match (m.degree(a), terminal_o(m, a)) {
        (4, 3..) | (3, 2..) => "Sac",
        (4, _) if double_o == 2 => "So2",
        (3, _) if double_o >= 1 => "Sox",
        (1, _) if around(m, a).any(|(_, o)| o == BondOrder::Double) => "S2",
        _ if atom.aromatic => "S2",
        (3, _) if atom.charge > 0 => "S3+",
        _ => "S3",
    }
}

/// Open Babel writes a formula's charge as repeated signs (`C2H8N2++`).
fn ob_formula(f: &str) -> String {
    let Some(k) = f.rfind(['+', '-']) else {
        return f.to_string();
    };
    let n = f[k + 1..].parse::<usize>().unwrap_or(1);
    format!("{}{}", &f[..k], f[k..=k].repeat(n))
}

fn molreport(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let mut out = String::new();
    let _ = writeln!(out, "TITLE: {}", first_line(&s.title));
    let _ = writeln!(
        out,
        "FORMULA: {}",
        ob_formula(&chematic_chem::calc_mol_formula(&m))
    );
    let _ = writeln!(out, "MASS: {:.4}", chematic_chem::molecular_weight(&m));
    let charges = chematic_chem::gasteiger_charges(&m);
    let hyb = chematic_chem::hybridization_per_atom(&m);
    let in_ring: Vec<bool> = chematic_perception::ring_membership(&m)
        .iter()
        .map(|r| !r.is_empty())
        .collect();
    for (a, atom) in m.atoms() {
        let k = a.0 as usize;
        let _ = writeln!(
            out,
            "ATOM: {:>9} {:>3} TYPE: {:<6} HYB: {:>2} CHARGE: {:>8.4}",
            k + 1,
            atom.element.symbol(),
            ob_type(&m, a, &in_ring),
            hybridization(hyb.get(k).copied().unwrap_or(0)),
            charges.get(k).copied().unwrap_or(0.0),
        );
    }
    for (b, bond) in m.bonds() {
        let order = match bond.order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Quadruple => 4,
            BondOrder::Aromatic => 5,
            _ => 1,
        };
        let _ = writeln!(
            out,
            "BOND: {:>9} START: {:>9} END: {:>9} ORDER: {:>3}",
            b.0,
            bond.atom1.0 + 1,
            bond.atom2.0 + 1,
            order
        );
    }
    Ok(out)
}
