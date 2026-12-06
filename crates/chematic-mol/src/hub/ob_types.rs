//! Open Babel's internal atom types (`C3`, `Car`, `Cac`, `O.co2`, `Ng+`
//! ...), as its molecule reports print them, and their numbers in its
//! MolPrint2D (`mpd`) descriptors.

use chematic_core::{AtomIdx, BondOrder, Element, Molecule};

/// Open Babel's type for every atom of `m`, on perceived aromaticity
/// (none for metal networks) and Kekulé bonds.
pub(super) fn types(m: &Molecule) -> Vec<String> {
    let mut perceived = if super::write::metal_network(m) {
        m.clone()
    } else {
        chematic_perception::apply_aromaticity(m)
    };
    let _ = chematic_perception::kekulize_inplace(&mut perceived);
    let m = &perceived;
    let in_ring: Vec<bool> = chematic_perception::ring_membership(m)
        .iter()
        .map(|r| !r.is_empty())
        .collect();
    m.atoms().map(|(a, _)| ob_type(m, a, &in_ring)).collect()
}

/// The number MolPrint2D gives a type; 26 for any other.
pub(super) fn mpd_number(t: &str) -> u8 {
    match t {
        "C3" => 1,
        "C2" | "Cac" | "C-" => 2,
        "Car" => 3,
        "C1" => 4,
        "N3" => 5,
        "N2" => 6,
        "N1" => 7,
        "O3" => 8,
        "O2" => 9,
        "S3" | "S3+" | "Sac" => 10,
        "Nar" => 11,
        "P3" | "P3+" | "Pac" => 12,
        "H" | "HO" => 13,
        "Br" => 14,
        "Cl" => 15,
        "F" => 16,
        "I" => 17,
        "S2" => 18,
        "Npl" | "Ng+" | "Ntr" => 19,
        "Na" => 21,
        "K" => 22,
        "Ca" => 23,
        "Li" => 24,
        "Al" => 25,
        "Si" => 27,
        "Nam" => 28,
        "Sox" => 29,
        "So2" => 30,
        "N3+" | "N4" | "Nox" => 31,
        "O-" | "O.co2" => 32,
        "C+" => 33,
        _ => 26,
    }
}

/// Open Babel's hybridization number: 1 sp, 2 sp2, 3 sp3, 0 otherwise.
pub(super) fn hybridization(code: u8) -> u8 {
    if (1..=3).contains(&code) { code } else { 0 }
}

/// Open Babel's atom type name: the SYBYL type without its dot
/// (`C.ar` -> `Car`, `N.pl3` -> `Npl`), refined for the functional groups
/// Open Babel names on their own (carboxylic acids, nitro and guanidine
/// nitrogens, sulfones, phosphates, charged atoms).
fn ob_type(m: &Molecule, a: AtomIdx, in_ring: &[bool]) -> String {
    let atom = m.atom(a);
    if atom.element == Element::H {
        let on_o = around(m, a).any(|(n, _)| m.atom(n).element == Element::O);
        return if on_o { "HO" } else { "H" }.into();
    }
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
