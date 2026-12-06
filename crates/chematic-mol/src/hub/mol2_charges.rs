//! Charge repairs for MOL2 records whose atom types leave the formal
//! charges open: Open Babel's sulfoxides (`S.3` with an `O.co2` oxygen and
//! the formal charges only in a `UNITY_ATOM_ATTR` section the RDKit
//! interpretation does not read) and neutral guanidines
//! and amidines typed `C.cat`, which the RDKit interpretation turns into a
//! cation or a zwitterion. Only for records with every hydrogen an atom.

use chematic_core::{AtomIdx, BondOrder, Chirality, Element, Molecule};

fn valence(m: &Molecule, a: AtomIdx) -> u32 {
    m.neighbors(a)
        .map(|(_, b)| match m.bond(b).order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => 1,
        })
        .sum()
}

/// With every hydrogen an atom, a lone single-bonded oxygen is an oxide
/// anion, and the sulfur, phosphorus or nitrogen carrying it one valence
/// over its normal count is the matching cation.
fn charge_from_valence(m: &mut Molecule) {
    let oxides: Vec<(AtomIdx, AtomIdx)> = m
        .atoms()
        .filter(|(i, a)| {
            a.element == Element::O && a.charge == 0 && m.degree(*i) == 1 && valence(m, *i) == 1
        })
        .filter_map(|(i, _)| m.neighbors(i).next().map(|(n, _)| (i, n)))
        .collect();
    for (o, centre) in oxides {
        m.set_charge(o, -1);
        let normal = match m.atom(centre).element {
            Element::N => 3,
            Element::S => 2,
            Element::P => 3,
            _ => continue,
        };
        let v = valence(m, centre);
        if m.atom(centre).charge == 0 && v == normal + 1 {
            m.set_charge(centre, 1);
        }
    }
}

fn is_single(o: BondOrder) -> bool {
    matches!(o, BondOrder::Single | BondOrder::Up | BondOrder::Down)
}

/// A nitrogen cation with only three valences is neutral; an `[N-]-C=[N+]`
/// pair is the neutral `N=C-N`.
fn neutral_amidines(m: &mut Molecule) -> bool {
    let mut shifted = false;
    let n_charged = |m: &Molecule, i: AtomIdx, q: i8| {
        let a = m.atom(i);
        a.element == Element::N && a.charge == q && !a.aromatic
    };
    for i in 0..m.atom_count() {
        let i = AtomIdx(i as u32);
        if n_charged(m, i, 1) && valence(m, i) == 3 {
            m.set_charge(i, 0);
        }
    }
    for i in 0..m.atom_count() {
        let minus = AtomIdx(i as u32);
        if !n_charged(m, minus, -1) {
            continue;
        }
        let pair = m.neighbors(minus).find_map(|(c, single)| {
            is_single(m.bond(single).order).then_some(())?;
            m.neighbors(c).find_map(|(plus, double)| {
                (plus != minus
                    && m.bond(double).order == BondOrder::Double
                    && n_charged(m, plus, 1))
                .then_some((c, single, double, plus))
            })
        });
        if let Some((c, single, double, plus)) = pair {
            // The E/Z marks described the old double bond.
            let marked: Vec<_> = [c, minus, plus]
                .iter()
                .flat_map(|&x| m.neighbors(x).map(|(_, b)| b).collect::<Vec<_>>())
                .filter(|&b| matches!(m.bond(b).order, BondOrder::Up | BondOrder::Down))
                .collect();
            for b in marked {
                m.set_bond_order(b, BondOrder::Single);
            }
            m.set_bond_order(single, BondOrder::Double);
            m.set_bond_order(double, BondOrder::Single);
            m.set_charge(minus, 0);
            m.set_charge(plus, 0);
            shifted = true;
        }
    }
    shifted
}

/// Formal charges the atom types left open (see the module notes). With
/// 3D coordinates, stereo the interpretation could not see on the
/// unrepaired graph (a sulfoxide's sulfur, an amidine's C=N) is perceived
/// again.
pub(super) fn repair(m: &mut Molecule, coords: &[[f64; 3]]) {
    if !m.atoms().any(|(_, a)| a.element == Element::H) {
        return;
    }
    let before: Vec<i8> = m.atoms().map(|(_, a)| a.charge).collect();
    charge_from_valence(m);
    let shifted = neutral_amidines(m);
    let changed = m.atoms().zip(&before).any(|((_, a), &q)| a.charge != q);
    if !coords.iter().any(|p| p[2] != 0.0) {
        return;
    }
    if changed {
        crate::mol2000::perceive_tetrahedral_from_3d_mol2(m, &super::graph::coords3d(coords));
    }
    if shifted {
        let xyz: Vec<(f64, f64, f64)> = coords.iter().map(|p| (p[0], p[1], p[2])).collect();
        chematic_perception::apply_ez_directions_from_3d(m, &xyz);
    }
}

/// Drops square-planar, trigonal-bipyramidal and octahedral tags.
pub(super) fn clear_polyhedral(m: &mut Molecule) {
    let tagged: Vec<AtomIdx> = m
        .atoms()
        .filter(|(_, a)| a.chirality != Chirality::None && !a.chirality.is_tetrahedral())
        .map(|(i, _)| i)
        .collect();
    for i in tagged {
        m.set_chirality(i, Chirality::None);
    }
}
