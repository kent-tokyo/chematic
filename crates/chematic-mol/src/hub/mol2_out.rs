//! Tripos MOL2 output for the hub: every hydrogen as an atom (readers such
//! as RDKit and Open Babel take the hydrogen count from the explicit
//! atoms) and SYBYL atom types, which those readers use for bond orders
//! and charges.

use chematic_core::{AtomIdx, BondOrder, Element, Molecule};

use super::graph::{graph, positions_or_layout};
use super::{HubOptions, HubStructure};
use crate::{Mol2AtomRecord, Mol2BondRecord, Mol2Record};

fn order_of(m: &Molecule, a: AtomIdx, b: AtomIdx) -> Option<BondOrder> {
    m.neighbors(a)
        .find(|(n, _)| *n == b)
        .map(|(_, bi)| m.bond(bi).order)
}

fn bonds(m: &Molecule, a: AtomIdx) -> impl Iterator<Item = (AtomIdx, BondOrder)> + '_ {
    m.neighbors(a).map(move |(n, bi)| (n, m.bond(bi).order))
}

fn count(m: &Molecule, a: AtomIdx, order: BondOrder) -> usize {
    bonds(m, a).filter(|(_, o)| *o == order).count()
}

fn is(m: &Molecule, a: AtomIdx, e: Element) -> bool {
    m.atom(a).element == e
}

/// A carbon or sulfur's oxygen neighbour carrying the double bond.
fn has_double_o(m: &Molecule, a: AtomIdx) -> bool {
    bonds(m, a).any(|(n, o)| o == BondOrder::Double && is(m, n, Element::O))
}

/// Oxygens of a carboxylate group `C(=O)[O-]` around carbon `c`.
fn carboxylate(m: &Molecule, c: AtomIdx) -> bool {
    let os: Vec<AtomIdx> = bonds(m, c)
        .filter(|(n, _)| is(m, *n, Element::O) && m.degree(*n) == 1)
        .map(|(n, _)| n)
        .collect();
    os.len() == 2
        && os
            .iter()
            .any(|&o| order_of(m, c, o) == Some(BondOrder::Double))
        && os.iter().any(|&o| m.atom(o).charge == -1)
}

/// Whether nitrogen `n` (three neighbours, single bonds) is conjugated:
/// next to an aromatic atom or a double bond, as in anilines, enamines and
/// sulfonamides.
fn conjugated(m: &Molecule, n: AtomIdx) -> bool {
    bonds(m, n).any(|(x, _)| {
        m.atom(x).aromatic
            || bonds(m, x)
                .any(|(y, o)| y != n && matches!(o, BondOrder::Double | BondOrder::Triple))
    })
}

fn amide_n(m: &Molecule, n: AtomIdx) -> bool {
    bonds(m, n).any(|(x, o)| {
        o == BondOrder::Single
            && is(m, x, Element::C)
            && bonds(m, x).any(|(y, oo)| {
                oo == BondOrder::Double && (is(m, y, Element::O) || is(m, y, Element::S))
            })
    })
}

fn carbon_type(m: &Molecule, a: AtomIdx) -> &'static str {
    let atom = m.atom(a);
    if atom.aromatic {
        return "C.ar";
    }
    let doubles = count(m, a, BondOrder::Double);
    if count(m, a, BondOrder::Triple) > 0 || doubles >= 2 {
        return "C.1";
    }
    // Guanidinium and amidinium centres, and plain carbocations.
    let n3 = bonds(m, a)
        .filter(|(n, _)| is(m, *n, Element::N) && m.degree(*n) + implicit_h(m, *n) == 3)
        .count();
    if atom.charge == 1 && m.degree(a) + implicit_h(m, a) == 3 {
        return "C.cat";
    }
    if doubles == 1 {
        let to_n_plus = bonds(m, a)
            .any(|(n, o)| o == BondOrder::Double && is(m, n, Element::N) && m.atom(n).charge == 1);
        if to_n_plus && n3 == 3 {
            return "C.cat";
        }
        return "C.2";
    }
    "C.3"
}

fn implicit_h(m: &Molecule, a: AtomIdx) -> usize {
    usize::from(chematic_core::implicit_hcount(m, a))
}

fn nitrogen_type(m: &Molecule, a: AtomIdx) -> &'static str {
    let atom = m.atom(a);
    let total = m.degree(a) + implicit_h(m, a);
    if count(m, a, BondOrder::Triple) > 0 || count(m, a, BondOrder::Double) >= 2 {
        return "N.1";
    }
    if atom.aromatic {
        return "N.ar";
    }
    if count(m, a, BondOrder::Double) == 1 {
        // Nitro and N-oxide nitrogens are planar with three neighbours.
        return if total == 3 { "N.pl3" } else { "N.2" };
    }
    if total == 4 {
        return "N.4";
    }
    if amide_n(m, a) {
        return "N.am";
    }
    if total == 3 && conjugated(m, a) {
        return "N.pl3";
    }
    "N.3"
}

fn oxygen_type(m: &Molecule, a: AtomIdx) -> &'static str {
    let mut it = bonds(m, a);
    match (it.next(), it.next()) {
        (Some((c, _)), None) if is(m, c, Element::C) && carboxylate(m, c) => "O.co2",
        (Some((_, BondOrder::Double)), None) => "O.2",
        _ if m.atom(a).aromatic => "O.2",
        _ => "O.3",
    }
}

fn sulfur_type(m: &Molecule, a: AtomIdx) -> &'static str {
    let double_o = bonds(m, a)
        .filter(|(n, o)| *o == BondOrder::Double && is(m, *n, Element::O))
        .count();
    match double_o {
        2.. => "S.O2",
        1 if m.degree(a) == 3 => "S.O",
        _ if m.atom(a).aromatic || count(m, a, BondOrder::Double) > 0 => "S.2",
        _ => "S.3",
    }
}

/// The SYBYL atom type of atom `a`.
pub(super) fn sybyl_type(m: &Molecule, a: AtomIdx) -> String {
    let atom = m.atom(a);
    if atom.wildcard {
        return "Du".to_string();
    }
    let e = atom.element;
    let t = match e {
        Element::C => carbon_type(m, a),
        Element::N => nitrogen_type(m, a),
        Element::O => oxygen_type(m, a),
        Element::S => sulfur_type(m, a),
        Element::P => "P.3",
        _ => return e.symbol().to_string(),
    };
    t.to_string()
}

/// The SYBYL bond type: `ar` inside aromatic rings and carboxylates, `am`
/// for an amide C-N.
fn bond_type(m: &Molecule, types: &[String], a: AtomIdx, b: AtomIdx, o: BondOrder) -> &'static str {
    let (ta, tb) = (types[a.0 as usize].as_str(), types[b.0 as usize].as_str());
    match o {
        _ if o == BondOrder::Aromatic || ta == "O.co2" || tb == "O.co2" => "ar",
        BondOrder::Single
            if (ta == "N.am" && tb == "C.2" || tb == "N.am" && ta == "C.2")
                && [a, b]
                    .iter()
                    .any(|&x| is(m, x, Element::C) && has_double_o(m, x)) =>
        {
            "am"
        }
        BondOrder::Single | BondOrder::Up | BondOrder::Down | BondOrder::Dative => "1",
        BondOrder::Double => "2",
        BondOrder::Triple => "3",
        // Zero-order, quadruple and query bonds.
        _ => "un",
    }
}

/// Angles closer than this are the same direction for hydrogen placement.
const ANGLE_TOLERANCE: f64 = 1e-9;

/// A direction in [0, 2π), rounded so that results which differ only in the
/// last bits between math libraries (glibc, macOS, Rust's libm in WASM) give
/// the same key, and a direction just below 2π counts as 0.
fn angle_key(angle: f64) -> f64 {
    use std::f64::consts::TAU;
    let a = (angle.rem_euclid(TAU) / ANGLE_TOLERANCE).round() * ANGLE_TOLERANCE;
    if a >= TAU - ANGLE_TOLERANCE { 0.0 } else { a }
}

/// Puts the hydrogens from index `first` on in the plane of a drawing,
/// 1 Å from their parent, each in the widest free angle around it.
fn place_in_plane(m: &Molecule, first: usize, points: &mut [chematic_core::Point3]) {
    use std::f64::consts::TAU;
    for i in first..m.atom_count() {
        let h = AtomIdx(i as u32);
        let parent = m.neighbors(h).next().map_or(h, |(p, _)| p);
        let p = points[parent.0 as usize];
        // Directions already taken: heavy neighbours and hydrogens placed.
        let mut angles: Vec<f64> = m
            .neighbors(parent)
            .map(|(n, _)| n)
            .filter(|n| n.0 < first as u32 || n.0 < h.0)
            .map(|n| {
                let q = points[n.0 as usize];
                angle_key((q.y - p.y).atan2(q.x - p.x))
            })
            .collect();
        angles.sort_by(f64::total_cmp);
        let a = match angles.as_slice() {
            [] => 0.0,
            [only] => only + TAU / 2.0,
            _ => {
                let gaps = angles
                    .iter()
                    .zip(angles.iter().cycle().skip(1))
                    .map(|(&x, &y)| (x, (y - x).rem_euclid(TAU)));
                // Equal gaps (a symmetric drawing) go to the first, smallest
                // angle: only a clearly wider gap wins, so the last bits of
                // the platform's atan2 never decide where the hydrogen goes.
                let (start, gap) = gaps.fold((0.0, -1.0), |best, g| {
                    if g.1 > best.1 + ANGLE_TOLERANCE {
                        g
                    } else {
                        best
                    }
                });
                start + if gap == 0.0 { TAU / 2.0 } else { gap / 2.0 }
            }
        };
        let r = |v: f64| (v * 1e4).round() / 1e4 + 0.0;
        points[i] = chematic_core::Point3::new(r(p.x + a.cos()), r(p.y + a.sin()), 0.0);
    }
}

/// Every structure written by the hub as one MOL2 record.
pub(super) fn write(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?.into_owned();
    let (p, flat) = positions_or_layout(s, &m)?;
    let coords = super::graph::coords3d(&p);
    let (m, coords) = if (0..m.atom_count()).any(|i| implicit_h(&m, AtomIdx(i as u32)) > 0) {
        let (mh, mut c) = chematic_3d::add_hydrogens_with_coords(&m, &coords)
            .map_err(|e| format!("adding hydrogens: {e}"))?;
        if flat {
            // A drawing stays flat: an H out of the plane would read as 3D.
            place_in_plane(&mh, m.atom_count(), &mut c.points);
        }
        (mh, c)
    } else {
        (m, coords)
    };
    let xyz: Vec<(f64, f64, f64)> = coords.points.iter().map(|q| (q.x, q.y, q.z)).collect();
    let types: Vec<String> = (0..m.atom_count())
        .map(|i| sybyl_type(&m, AtomIdx(i as u32)))
        .collect();
    // Kekulé bonds: a reader must turn `ar` bonds back into a Kekulé form,
    // and RDKit cannot when a ring carries an exocyclic C=O (a pyridone).
    // Aromatic rings keep their `.ar` atom types.
    let mut m = m;
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let title = s.title.lines().next().unwrap_or("").trim();
    let record = Mol2Record {
        coords: xyz,
        name: if title.is_empty() { "chematic" } else { title }.into(),
        molecule_type: "SMALL".into(),
        charge_type: "NO_CHARGES".into(),
        molecule_tail: Vec::new(),
        atoms: m
            .atoms()
            .map(|(idx, atom)| Mol2AtomRecord {
                atom_id: idx.0 + 1,
                atom_name: format!("{}{}", crate::mol2_tripos::atom_symbol(atom), idx.0 + 1),
                atom_type: types[idx.0 as usize].clone(),
                subst_id: Some(1),
                subst_name: Some("UNL1".into()),
                partial_charge: Some(0.0),
                status_bits: Vec::new(),
            })
            .collect(),
        bonds: m
            .bonds()
            .map(|(idx, b)| Mol2BondRecord {
                bond_id: idx.0 + 1,
                atom1_id: b.atom1.0 + 1,
                atom2_id: b.atom2.0 + 1,
                bond_type: bond_type(&m, &types, b.atom1, b.atom2, b.order).to_string(),
                status_bits: Vec::new(),
            })
            .collect(),
        duplicate_bonds: Vec::new(),
        unity_atom_attributes: Vec::new(),
        opaque_sections: Vec::new(),
        molecule: m,
    };
    Ok(crate::write_mol2_record(&record))
}

#[cfg(test)]
mod tests {
    use super::angle_key;
    use std::f64::consts::TAU;

    #[test]
    fn angle_keys_ignore_last_bit_noise() {
        let third = TAU / 3.0;
        assert_eq!(angle_key(third), angle_key(third + 4e-16));
        assert_eq!(angle_key(-1e-15), 0.0);
        assert_eq!(angle_key(TAU - 1e-12), 0.0);
        assert!((angle_key(-third) - 2.0 * third).abs() < 1e-9);
    }

    #[test]
    fn three_equal_gaps_put_the_hydrogen_in_the_first() {
        // CNC(=N)NCCCC(N)[PH](=O)O: phosphorus has three neighbours 120
        // degrees apart in the drawing, so all free angles tie. The
        // hydrogen goes into the gap after the smallest angle on every
        // platform (it used to depend on the platform's atan2).
        let o = crate::HubOptions::default();
        let s = crate::hub_read("smi", "CNC(=N)NCCCC(N)[PH](=O)O", &o).unwrap();
        let text = crate::hub_write("mol2", &s, &o).unwrap();
        let line = |name: &str| {
            text.lines()
                .find(|l| l.split_whitespace().nth(1) == Some(name))
                .unwrap()
                .split_whitespace()
                .skip(2)
                .take(2)
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let (p, h) = (line("P11"), line("H29"));
        assert!((h[0] - p[0] - 0.5).abs() < 1e-3, "{text}");
        assert!((h[1] - p[1] - 0.866).abs() < 1e-3, "{text}");
    }
}
