//! CX fields that change the molecule itself: radicals (`^n:`) and
//! double-bond configurations (`c:`, `t:`, `ctu:`).

use chematic_core::{AtomIdx, BondIdx, BondOrder, Molecule};
use std::collections::{HashSet, VecDeque};

use super::block_fields::is_digit_token;

/// Smallest ring in which a double bond can be declared cis or trans.
const MIN_STEREO_RING: usize = 8;

/// What a `c:`, `t:` or `ctu:` field says about a double bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Configuration {
    Cis,
    Trans,
    Unknown,
}

/// Reads a `c:`/`t:`/`ctu:` field, or a bare bond index continuing one.
/// Returns false when `field` is neither.
pub(super) fn parse_field(
    field: &str,
    current: &mut Option<Configuration>,
    out: &mut Vec<(BondIdx, Configuration)>,
) -> bool {
    let prefixed = [
        ("c:", Configuration::Cis),
        ("t:", Configuration::Trans),
        ("ctu:", Configuration::Unknown),
    ]
    .into_iter()
    .find_map(|(prefix, kind)| Some((kind, field.strip_prefix(prefix)?)));
    let (kind, index) = match (prefixed, *current) {
        (Some(found), _) => found,
        (None, Some(kind)) if is_digit_token(field) => (kind, field),
        _ => {
            *current = None;
            return false;
        }
    };
    *current = Some(kind);
    if let Ok(index) = index.trim().parse() {
        out.push((BondIdx(index), kind));
    }
    true
}

/// Unpaired electrons of a CX radical class.
fn electrons(class: u8) -> u8 {
    match class {
        1 => 1,
        2..=4 => 2,
        5..=7 => 3,
        _ => 0,
    }
}

/// Take the unpaired electrons out of the hydrogens an organic-subset atom
/// would otherwise have. A bracket atom already states its count.
pub(super) fn apply_radicals(mol: &mut Molecule, radicals: &[Option<u8>]) {
    for (index, class) in radicals.iter().enumerate() {
        let idx = AtomIdx(index as u32);
        let Some(class) = *class else { continue };
        if mol.atom(idx).wildcard || mol.atom(idx).hydrogen_count.is_some() {
            continue;
        }
        let hydrogens = chematic_core::valence::valence_inferred_hcount(mol, idx)
            .saturating_sub(electrons(class));
        mol.set_hydrogen_count(idx, Some(hydrogens));
    }
}

/// Apply the declared configurations. The reference atoms are, as in RDKit,
/// the lowest-numbered neighbor at each end of the double bond.
pub(super) fn apply_configurations(mol: &mut Molecule, declared: &[(BondIdx, Configuration)]) {
    if declared.is_empty() {
        return;
    }
    let ranks = crate::morgan_ranks(mol);
    let listed: Vec<(BondIdx, Configuration)> = declared
        .iter()
        .copied()
        .filter(|&(bond, _)| {
            (bond.0 as usize) < mol.bond_count()
                && mol.bond(bond).order == BondOrder::Double
                && !in_small_ring(mol, bond)
                && !has_equivalent_substituents(mol, bond, &ranks)
        })
        .collect();
    let doubles: HashSet<BondIdx> = listed.iter().map(|&(bond, _)| bond).collect();
    // The block overrides `/` and `\` written around the same double bonds.
    for &(bond, _) in &listed {
        for single in substituent_bonds(mol, bond) {
            if !serves_another_double_bond(mol, single, &doubles) {
                clear_mark(mol, single);
            }
        }
    }
    for (bond, configuration) in listed {
        match configuration {
            Configuration::Unknown => mol.set_bond_stereo_unspecified(bond),
            known => set_configuration(mol, bond, known == Configuration::Cis),
        }
    }
}

/// Two equivalent substituents on one end leave nothing to be cis or trans.
fn has_equivalent_substituents(mol: &Molecule, double: BondIdx, ranks: &[u64]) -> bool {
    let (left, right) = (mol.bond(double).atom1, mol.bond(double).atom2);
    [(left, right), (right, left)]
        .into_iter()
        .any(|(end, partner)| {
            let mut seen = HashSet::new();
            mol.neighbors(end)
                .filter(|&(atom, _)| atom != partner)
                .any(|(atom, _)| !seen.insert(ranks[atom.0 as usize]))
        })
}

fn in_small_ring(mol: &Molecule, double: BondIdx) -> bool {
    let (start, goal) = (mol.bond(double).atom1, mol.bond(double).atom2);
    let mut seen = HashSet::from([start]);
    let mut queue = VecDeque::from([(start, 1usize)]);
    while let Some((atom, size)) = queue.pop_front() {
        if size >= MIN_STEREO_RING - 1 {
            continue;
        }
        for (next, bond) in mol.neighbors(atom) {
            if bond == double {
                continue;
            }
            if next == goal {
                return true;
            }
            if seen.insert(next) {
                queue.push_back((next, size + 1));
            }
        }
    }
    false
}

/// The bonds from either end of `double` to its other neighbors.
fn substituent_bonds(mol: &Molecule, double: BondIdx) -> Vec<BondIdx> {
    [mol.bond(double).atom1, mol.bond(double).atom2]
        .into_iter()
        .flat_map(|end| mol.neighbors(end).map(|(_, bond)| bond))
        .filter(|&bond| bond != double)
        .collect()
}

fn serves_another_double_bond(mol: &Molecule, single: BondIdx, listed: &HashSet<BondIdx>) -> bool {
    [mol.bond(single).atom1, mol.bond(single).atom2]
        .into_iter()
        .flat_map(|end| mol.neighbors(end))
        .any(|(_, bond)| mol.bond(bond).order == BondOrder::Double && !listed.contains(&bond))
}

fn clear_mark(mol: &mut Molecule, bond: BondIdx) {
    if matches!(mol.bond(bond).order, BondOrder::Up | BondOrder::Down) {
        mol.set_bond_order(bond, BondOrder::Single);
    }
    mol.clear_bond_direction(bond);
}

/// Whether the substituent across `bond` is marked above `end`, if marked.
fn above(mol: &Molecule, end: AtomIdx, bond: BondIdx) -> Option<bool> {
    let entry = mol.bond(bond);
    let (mark, anchor) = match mol.bond_direction(bond) {
        Some(mark) => (mark, mol.bond_direction_anchor(bond).unwrap_or(entry.atom1)),
        None => (entry.order, entry.atom1),
    };
    let up = match mark {
        BondOrder::Up => true,
        BondOrder::Down => false,
        _ => return None,
    };
    Some(up == (anchor == end))
}

/// The substituent bond at `end` that carries a mark, with its side, else
/// the bond to the reference atom, unmarked.
fn end_mark(
    mol: &Molecule,
    end: AtomIdx,
    double: BondIdx,
) -> Option<(BondIdx, bool, Option<bool>)> {
    let mut neighbors: Vec<(AtomIdx, BondIdx)> =
        mol.neighbors(end).filter(|&(_, b)| b != double).collect();
    neighbors.sort_unstable_by_key(|&(atom, _)| atom.0);
    let reference = neighbors.first()?.0;
    if let Some((atom, bond, side)) = neighbors
        .iter()
        .find_map(|&(atom, bond)| Some((atom, bond, above(mol, end, bond)?)))
    {
        // Two substituents of one atom lie on opposite sides.
        let reference_side = if atom == reference { side } else { !side };
        return Some((bond, atom == reference, Some(reference_side)));
    }
    Some((neighbors[0].1, true, None))
}

fn set_configuration(mol: &mut Molecule, double: BondIdx, cis: bool) {
    let (left, right) = (mol.bond(double).atom1, mol.bond(double).atom2);
    let (Some(a), Some(b)) = (end_mark(mol, left, double), end_mark(mol, right, double)) else {
        return;
    };
    let mark = |mol: &mut Molecule, bond: BondIdx, end: AtomIdx, up: bool| {
        mol.set_bond_direction(bond, if up { BondOrder::Up } else { BondOrder::Down });
        mol.set_bond_direction_anchor(bond, end);
    };
    match (a.2, b.2) {
        (Some(_), Some(_)) => {}
        (Some(side), None) => mark(mol, b.0, right, side == cis),
        (None, Some(side)) => mark(mol, a.0, left, side == cis),
        (None, None) => {
            mark(mol, a.0, left, true);
            mark(mol, b.0, right, cis);
        }
    }
}
