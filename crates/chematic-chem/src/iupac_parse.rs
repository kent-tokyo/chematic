//! English systematic name with stereodescriptors to structure.
//!
//! [`chematic_iupac::parse_name`] reads the constitution; this adds the
//! leading `(2R,3E)-` descriptors, checked with the CIP engine (#2458).

use chematic_core::{
    AtomIdx, BondIdx, BondOrder, Chirality, CipCode, Molecule, MoleculeBuilder, STEREO_H_SENTINEL,
};
use chematic_iupac::{NameError, NameErrorKind, parse_name, parse_name_systematic};

use crate::CipMode;

/// Most descriptors one name may carry.
const MAX_DESCRIPTORS: usize = 16;

#[derive(Debug, Clone, Copy)]
struct Descriptor {
    locant: Option<usize>,
    code: CipCode,
}

/// The `(2R,3E)-` block at the start of `name`: its descriptors and length.
fn stereo_prefix(name: &str) -> Option<(Vec<Descriptor>, usize)> {
    let (inside, _) = name.strip_prefix('(')?.split_once(")-")?;
    let descriptors = inside
        .split(',')
        .map(|item| {
            let code = match item.chars().last()? {
                'R' => CipCode::R,
                'S' => CipCode::S,
                'E' => CipCode::E,
                'Z' => CipCode::Z,
                _ => return None,
            };
            let digits = item.get(..item.len() - 1)?;
            let locant = if digits.is_empty() {
                None
            } else {
                Some(digits.parse().ok()?)
            };
            Some(Descriptor { locant, code })
        })
        .collect::<Option<Vec<_>>>()?;
    Some((descriptors, inside.len() + 3))
}

/// Where a descriptor applies.
#[derive(Debug, Clone, Copy)]
enum Target {
    Centre(AtomIdx, CipCode),
    Double(BondIdx, CipCode),
}

/// Read an English chemical name, with its stereodescriptors, into a
/// molecule.
///
/// Everything [`chematic_iupac::parse_name`] reads. A leading block such as
/// `(2R)-`, `(E)-` or `(2E,4Z)-` on a plain systematic name is placed by its
/// parent-chain locants, and a descriptor the structure cannot carry is
/// refused.
///
/// ```
/// let mol = chematic_chem::name_to_mol("(2R)-butan-2-ol").unwrap();
/// assert_eq!(chematic_chem::iupac_name_stereo(&mol).unwrap(), "(R)-butan-2-ol");
/// ```
pub fn name_to_mol(name: &str) -> Result<Molecule, NameError> {
    // `parse_name` also reads descriptors anywhere in a name, and refuses one
    // that the structure cannot carry.
    read_prefixed(name).or_else(|error| {
        if leaves_the_place_open(name.trim_start()) {
            return Err(error);
        }
        parse_name(name).map_err(|_| error)
    })
}

/// Whether a leading descriptor without a locant was not placed on a structure
/// that was read: OPSIN's rules would pick one of the places silently.
fn leaves_the_place_open(name: &str) -> bool {
    stereo_prefix(name).is_some_and(|(descriptors, length)| {
        descriptors.iter().any(|d| d.locant.is_none())
            && parse_name_systematic(&name[length..]).is_ok()
    })
}

/// A structure read from a name, with what the reading leaves open.
#[derive(Clone)]
#[non_exhaustive]
pub struct NameReading {
    pub molecule: Molecule,
    /// Empty when [`name_to_mol`] reads the name too. Otherwise, why the name
    /// may not mean only this structure.
    pub warnings: Vec<String>,
}

/// As [`name_to_mol`], but a name it refuses is still read where OPSIN's rules
/// give a structure, and the doubts are returned as warnings: a position the
/// name leaves open, a stereodescriptor left out, or an unstated ratio of
/// components.
///
/// ```
/// let reading = chematic_chem::name_to_mol_report("sodium;sulfate").unwrap();
/// assert_eq!(reading.warnings.len(), 1);
/// assert!(chematic_chem::name_to_mol("sodium;sulfate").is_err());
/// ```
pub fn name_to_mol_report(name: &str) -> Result<NameReading, NameError> {
    let error = match name_to_mol(name) {
        Ok(molecule) => {
            return Ok(NameReading {
                molecule,
                warnings: Vec::new(),
            });
        }
        Err(error) => error,
    };
    if matches!(error.kind, NameErrorKind::Empty | NameErrorKind::TooLarge) {
        return Err(error);
    }
    let Ok(mut reading) = chematic_iupac::opsin::read_lenient(name.trim()) else {
        return Err(error);
    };
    chematic_perception::aromatize(&mut reading.molecule);
    let mut warnings = reading.warnings;
    if warnings.is_empty() {
        warnings.push(format!("The name was refused: {error}"));
    }
    Ok(NameReading {
        molecule: reading.molecule,
        warnings,
    })
}

fn read_prefixed(name: &str) -> Result<Molecule, NameError> {
    let trimmed = name.trim_start();
    let Some((descriptors, length)) = stereo_prefix(trimmed) else {
        return parse_name_systematic(name);
    };
    let skipped = name.len() - trimmed.len() + length;
    let prefix = name.len() - trimmed.len()..skipped;
    let fail = |kind| NameError {
        kind,
        span: prefix.clone(),
    };
    let molecule = parse_name_systematic(&name[skipped..]).map_err(|mut error| {
        error.span = error.span.start + skipped..error.span.end + skipped;
        error
    })?;
    if descriptors.len() > MAX_DESCRIPTORS {
        return Err(fail(NameErrorKind::TooLarge));
    }
    let targets = descriptors
        .iter()
        .map(|&d| target(&molecule, d))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| fail(NameErrorKind::Locant))?;
    apply(&molecule, &targets).ok_or_else(|| fail(NameErrorKind::Unsupported))
}

fn double_bonds(mol: &Molecule) -> impl Iterator<Item = (BondIdx, AtomIdx, AtomIdx)> {
    mol.bonds()
        .filter(|(_, b)| {
            b.order == BondOrder::Double
                && mol.atom(b.atom1).element.atomic_number() == 6
                && mol.atom(b.atom2).element.atomic_number() == 6
        })
        .map(|(i, b)| (i, b.atom1, b.atom2))
}

/// A carbon with four different-looking places: four single bonds, counting
/// at most one hydrogen.
fn may_be_centre(mol: &Molecule, atom: AtomIdx) -> bool {
    mol.atom(atom).element.atomic_number() == 6
        && !mol.atom(atom).aromatic
        && mol.neighbors(atom).count() >= 3
        && mol
            .neighbors(atom)
            .all(|(_, b)| mol.bond(b).order == BondOrder::Single)
}

/// The atom or bond a descriptor names. `parse_name` puts the parent atoms
/// first, in locant order.
fn target(mol: &Molecule, descriptor: Descriptor) -> Option<Target> {
    let Descriptor { locant, code } = descriptor;
    let index = match locant {
        Some(n) => Some(AtomIdx(u32::try_from(n.checked_sub(1)?).ok()?)),
        None => None,
    };
    if matches!(code, CipCode::E | CipCode::Z) {
        let mut found = double_bonds(mol).filter(|&(_, a, b)| match index {
            // The locant is the lower-numbered end of the bond.
            Some(i) => a.0.min(b.0) == i.0,
            None => true,
        });
        let (bond, ..) = found.next()?;
        return found.next().is_none().then_some(Target::Double(bond, code));
    }
    let atom = match index {
        Some(i) => Some(i).filter(|&i| (i.0 as usize) < mol.atom_count() && may_be_centre(mol, i)),
        None => {
            // The only atom that takes an R/S label.
            let mut found = mol.atoms().map(|(i, _)| i).filter(|&i| {
                may_be_centre(mol, i)
                    && rebuild(mol, &[(i, Chirality::Clockwise)], &[])
                        .is_some_and(|m| code_of(&m, i).is_some())
            });
            let first = found.next()?;
            found.next().is_none().then_some(first)
        }
    }?;
    Some(Target::Centre(atom, code))
}

/// `mol` with the given chiral centres and directional single bonds.
fn rebuild(
    mol: &Molecule,
    centres: &[(AtomIdx, Chirality)],
    directions: &[(BondIdx, BondOrder)],
) -> Option<Molecule> {
    let mut builder = MoleculeBuilder::with_capacity(mol.atom_count(), mol.bond_count());
    for (index, atom) in mol.atoms() {
        let mut atom = atom.clone();
        if let Some(&(_, chirality)) = centres.iter().find(|c| c.0 == index) {
            atom.chirality = chirality;
            let h = chematic_core::implicit_hcount(mol, index);
            atom.hydrogen_count = Some(h);
        }
        builder.add_atom(atom);
    }
    for (index, bond) in mol.bonds() {
        let order = directions
            .iter()
            .find(|d| d.0 == index)
            .map_or(bond.order, |d| d.1);
        builder.add_bond(bond.atom1, bond.atom2, order).ok()?;
    }
    for &(index, _) in centres {
        let mut order: Vec<u32> = mol.neighbors(index).map(|(n, _)| n.0).collect();
        if order.len() == 3 {
            order.push(STEREO_H_SENTINEL);
        }
        builder.set_stereo_neighbor_order(index, order);
    }
    Some(builder.build())
}

fn code_of(mol: &Molecule, atom: AtomIdx) -> Option<CipCode> {
    let cip = crate::assign_cip_with_mode(mol, CipMode::Accurate).ok()?;
    cip.assignments
        .iter()
        .find(|a| a.0 == atom && matches!(a.1, CipCode::R | CipCode::S))
        .map(|a| a.1)
}

fn bond_code(mol: &Molecule, bond: BondIdx) -> Option<CipCode> {
    crate::cip::assign_ez_bonds_with_mode(mol, CipMode::Accurate)
        .into_iter()
        .find(|a| a.0 == bond)
        .map(|a| a.1)
}

/// The single bond that carries a double bond's direction on the `end` side,
/// preferring one that already has a direction.
fn side_bond(mol: &Molecule, end: AtomIdx, directions: &[(BondIdx, BondOrder)]) -> Option<BondIdx> {
    let singles = || {
        mol.neighbors(end)
            .filter(|&(_, b)| mol.bond(b).order == BondOrder::Single)
            .map(|(_, b)| b)
    };
    singles()
        .find(|b| directions.iter().any(|d| d.0 == *b))
        .or_else(|| singles().next())
}

/// Choose directions and chiralities so that every target gets its code.
fn apply(mol: &Molecule, targets: &[Target]) -> Option<Molecule> {
    let mut directions: Vec<(BondIdx, BondOrder)> = Vec::new();
    for &target in targets {
        let Target::Double(bond, code) = target else {
            continue;
        };
        let entry = mol.bond(bond);
        let first = side_bond(mol, entry.atom1, &directions)?;
        let second = side_bond(mol, entry.atom2, &directions)?;
        let set = |list: &mut Vec<(BondIdx, BondOrder)>, b: BondIdx, order| {
            list.retain(|d| d.0 != b);
            list.push((b, order));
        };
        let keep = |b: BondIdx| directions.iter().find(|d| d.0 == b).map(|d| d.1);
        let both = [BondOrder::Up, BondOrder::Down];
        let firsts = keep(first).map_or(both.to_vec(), |o| vec![o]);
        let seconds = keep(second).map_or(both.to_vec(), |o| vec![o]);
        let chosen = firsts.iter().find_map(|&a| {
            seconds.iter().find_map(|&b| {
                let mut trial = directions.clone();
                set(&mut trial, first, a);
                set(&mut trial, second, b);
                let built = rebuild(mol, &[], &trial)?;
                (bond_code(&built, bond) == Some(code)).then_some(trial)
            })
        })?;
        directions = chosen;
    }
    let mut centres: Vec<(AtomIdx, Chirality)> = targets
        .iter()
        .filter_map(|t| match *t {
            Target::Centre(atom, _) => Some((atom, Chirality::Clockwise)),
            Target::Double(..) => None,
        })
        .collect();
    // Flip the centres that read wrong; one centre's label can depend on
    // another's, so repeat, then check everything.
    for _ in 0..=centres.len() {
        let built = rebuild(mol, &centres, &directions)?;
        let wrong = targets.iter().find_map(|t| match *t {
            Target::Centre(atom, code) => (code_of(&built, atom) != Some(code)).then_some(atom),
            Target::Double(bond, code) => {
                (bond_code(&built, bond) != Some(code)).then_some(AtomIdx(u32::MAX))
            }
        });
        let Some(atom) = wrong else {
            return Some(built);
        };
        let centre = centres.iter_mut().find(|c| c.0 == atom)?;
        centre.1 = match centre.1 {
            Chirality::Clockwise => Chirality::CounterClockwise,
            _ => Chirality::Clockwise,
        };
    }
    None
}
