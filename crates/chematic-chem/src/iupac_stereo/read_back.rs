//! Places stereodescriptors in a name by reading candidate names back.
//!
//! The base namer does not report how it numbered substituents, so each
//! descriptor is tried at each bracket opening with each locant. A place is
//! kept when the name reads to the input with exactly the stereo placed so
//! far, so the result is never a guess.

use std::collections::HashSet;

use chematic_core::{AtomIdx, BondOrder, Chirality, Molecule};

/// Most stated elements searched for.
const MAX_DESCRIPTORS: usize = 6;
/// Highest locant tried.
const MAX_LOCANT: usize = 12;

/// `base` with every descriptor placed, or `None`.
pub(super) fn place(
    mol: &Molecule,
    base: &str,
    descriptors: &[(Vec<AtomIdx>, char)],
) -> Option<String> {
    if descriptors.len() > MAX_DESCRIPTORS {
        return None;
    }
    // The start of the name, of each word and of each bracketed group.
    let mut points: Vec<usize> = vec![0];
    points.extend(
        base.char_indices()
            .filter(|&(_, c)| matches!(c, '(' | '[' | '{' | ' '))
            .map(|(i, _)| i + 1),
    );
    let mut placed: Vec<(usize, usize, char)> = Vec::new();
    let mut matched = vec![false; descriptors.len()];
    // Places where a name did not read: (point, locant, is a double bond).
    // Whether a bracket has a centre or double bond with that locant does not
    // depend on the letter or on the other descriptors.
    let mut unreadable: HashSet<(usize, usize, bool)> = HashSet::new();
    let wanted = |matched: &[bool], extra: usize| {
        let kept: Vec<AtomIdx> = descriptors
            .iter()
            .enumerate()
            .filter(|&(i, _)| i == extra || matched[i])
            .flat_map(|(_, (atoms, _))| atoms.iter().copied())
            .collect();
        identity(&keep_stereo(mol, &kept))
    };
    while matched.contains(&false) {
        let targets: Vec<(usize, String)> = (0..descriptors.len())
            .filter(|&i| !matched[i])
            .map(|i| (i, wanted(&matched, i)))
            .collect();
        let found = points.iter().find_map(|&point| {
            (1..=MAX_LOCANT).find_map(|locant| {
                let mut codes: Vec<char> = targets.iter().map(|&(i, _)| descriptors[i].1).collect();
                codes.sort_unstable();
                codes.dedup();
                codes.into_iter().find_map(|code| {
                    let place = (point, locant, matches!(code, 'E' | 'Z'));
                    if unreadable.contains(&place) {
                        return None;
                    }
                    if placed.iter().any(|&(p, l, _)| p == point && l == locant) {
                        return None;
                    }
                    let mut trial = placed.clone();
                    trial.push((point, locant, code));
                    let Ok(read) = chematic_iupac::parse_name(&write(base, &trial)) else {
                        unreadable.insert(place);
                        return None;
                    };
                    let read = identity(&read);
                    let (i, _) = targets
                        .iter()
                        .find(|(i, target)| descriptors[*i].1 == code && *target == read)?;
                    Some((*i, (point, locant, code)))
                })
            })
        });
        let (i, placement) = found?;
        matched[i] = true;
        placed.push(placement);
    }
    let name = write(base, &placed);
    let read = chematic_iupac::parse_name(&name).ok()?;
    (identity(&read) == identity(mol)).then_some(name)
}

/// `base` with `(1R,3S)-` inserted at each point that has descriptors.
fn write(base: &str, placed: &[(usize, usize, char)]) -> String {
    let mut sorted = placed.to_vec();
    sorted.sort_unstable();
    let mut name = base.to_string();
    let mut groups: Vec<(usize, Vec<String>)> = Vec::new();
    for (point, locant, code) in sorted {
        let part = format!("{locant}{code}");
        match groups.last_mut() {
            Some((p, parts)) if *p == point => parts.push(part),
            _ => groups.push((point, vec![part])),
        }
    }
    for (point, parts) in groups.into_iter().rev() {
        name.insert_str(point, &format!("({})-", parts.join(",")));
    }
    name
}

fn identity(mol: &Molecule) -> String {
    chematic_smiles::canonical_smiles(&chematic_perception::apply_aromaticity(mol))
}

/// `mol` with the stereo of atoms outside `kept` removed.
fn keep_stereo(mol: &Molecule, kept: &[AtomIdx]) -> Molecule {
    let mut out = mol.clone();
    for (idx, atom) in mol.atoms() {
        if atom.chirality != Chirality::None && !kept.contains(&idx) {
            out.set_chirality(idx, Chirality::None);
        }
    }
    let beside_kept = |atom: AtomIdx| {
        kept.contains(&atom)
            && mol
                .neighbors(atom)
                .any(|(_, b)| mol.bond(b).order == BondOrder::Double)
    };
    for (bond, entry) in mol.bonds() {
        if matches!(entry.order, BondOrder::Up | BondOrder::Down)
            && !beside_kept(entry.atom1)
            && !beside_kept(entry.atom2)
        {
            out.set_bond_order(bond, BondOrder::Single);
        }
    }
    out
}
