//! A name to a molecule, trying the parses as `NameToStructure` does.

use std::collections::{HashMap, HashSet};

use chematic_core::implicit_hcount;
use chematic_core::{
    Atom, AtomIdx, BondIdx, BondOrder, Chirality, Element, Molecule, MoleculeBuilder,
    STEREO_H_SENTINEL,
};

use super::Error;
use super::build_state::BuildState;
use super::chem::{AtomId, AtomParity, BondStereoValue, FragId, StereoGroupType};
use super::component_generator;
use super::mixture;
use super::parser::parse;
use super::tree::Tree;

/// The structure read from a name.
#[derive(Clone)]
pub struct Reading {
    pub molecule: Molecule,
    /// Reasons the name may not mean only this structure.
    pub warnings: Vec<String>,
}

/// Most components of a `;` mixture.
const MAX_COMPONENTS: usize = 64;

/// Read `name` by OPSIN's rules. Beyond them, a mixture written as names
/// joined by `;`, as PubChem does, is read component by component.
///
/// A name longer than 1000 bytes is refused, as by [`crate::parse_name`].
pub fn read(name: &str) -> Result<Reading, Error> {
    read_mixture(name, false)
}

/// As [`read`], but a stereodescriptor that fits nothing is left out, with a
/// warning, instead of the name being refused.
pub fn read_lenient(name: &str) -> Result<Reading, Error> {
    read(name).or_else(|_| read_mixture(name, true))
}

fn read_mixture(name: &str, lenient: bool) -> Result<Reading, Error> {
    if name.len() > crate::parse::MAX_NAME_LEN {
        return Err(Error::new("name too long"));
    }
    let refused = match read_with(name, lenient) {
        Ok(reading) => return Ok(reading),
        Err(error) => error,
    };
    let parts = components(name);
    if parts.len() < 2 || parts.len() > MAX_COMPONENTS {
        return Err(refused);
    }
    let mut mixture: Option<Reading> = None;
    for part in parts {
        let reading = read_with(part, lenient)?;
        match &mut mixture {
            None => mixture = Some(reading),
            Some(all) => {
                all.molecule = all.molecule.append_molecule(&reading.molecule).0;
                all.warnings.extend(reading.warnings);
            }
        }
    }
    let mut mixture = mixture.ok_or(refused)?;
    mixture::balance(&mut mixture);
    Ok(mixture)
}

/// `name` cut at the semicolons that are not inside brackets.
fn components(name: &str) -> Vec<&str> {
    let (mut depth, mut from) = (0_i32, 0);
    let mut parts = Vec::new();
    for (at, c) in name.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ';' if depth == 0 => {
                parts.push(name[from..at].trim());
                from = at + 1;
            }
            _ => {}
        }
    }
    parts.push(name[from..].trim());
    parts
}

fn read_with(name: &str, lenient: bool) -> Result<Reading, Error> {
    let mut first_with_warnings = None;
    let mut failure = None;
    for tree in parse(name)? {
        match read_parse(tree, lenient) {
            Ok(reading) if reading.warnings.is_empty() => return Ok(reading),
            Ok(reading) => {
                first_with_warnings.get_or_insert(reading);
            }
            Err(error) => {
                failure.get_or_insert(error);
            }
        }
    }
    first_with_warnings.ok_or_else(|| failure.unwrap_or_else(|| Error::new("No parse")))
}

fn read_parse(mut tree: Tree, lenient: bool) -> Result<Reading, Error> {
    component_generator::process_parse(&mut tree).map_err(|e| Error::new(e.to_string()))?;
    let mut state = BuildState::new(tree);
    state.lenient_stereo = lenient;
    state.process_parse()?;
    let frag = state.build_fragment()?;
    let (molecule, axial) = molecule(&state, frag)?;
    let mut warnings: Vec<String> = state.warnings.iter().map(|w| w.message.clone()).collect();
    if axial {
        warnings.push("Axial configuration is not carried by the structure".into());
    }
    Ok(Reading { molecule, warnings })
}

/// The molecule of `frag`, and whether it has an axial configuration that
/// could not be written to it.
fn molecule(state: &BuildState, frag: FragId) -> Result<(Molecule, bool), Error> {
    let source = &state.mol;
    let atoms = &source.frag(frag).atoms;
    let folded = foldable_hydrogens(state, atoms);
    let mut builder = MoleculeBuilder::with_capacity(atoms.len(), atoms.len() + 4);
    let kept = || atoms.iter().filter(|id| !folded.contains(id));
    let index: HashMap<AtomId, AtomIdx> = kept()
        .enumerate()
        .map(|(i, &id)| (id, AtomIdx(i as u32)))
        .collect();
    let groups = group_sizes(state, atoms);
    let mut orders = Vec::new();
    let mut hydrogens = Vec::with_capacity(atoms.len());
    let too_big = || Error::new("Value out of range in structure");
    for &id in kept() {
        let a = source.atom(id);
        let element = Element::from_atomic_number(a.element)
            .ok_or_else(|| Error::new("Unsupported element"))?;
        let mut atom = Atom::new(element);
        atom.charge = i8::try_from(a.charge).map_err(|_| too_big())?;
        atom.isotope = a
            .isotope
            .map(u16::try_from)
            .transpose()
            .map_err(|_| too_big())?;
        // A lone racemic or relative centre says nothing a plain structure can.
        let parity = a.parity.filter(|p| {
            p.group.kind == StereoGroupType::Absolute
                || groups.get(&(p.group.kind as u8, p.group.number)) != Some(&1)
        });
        if let Some((order, chirality)) = parity.and_then(|p| tetrahedron(id, p, &index, &folded)) {
            atom.chirality = chirality;
            orders.push((id, order));
        }
        builder.add_atom(atom);
        let implicit = source.substitutable_hydrogens(id);
        let explicit = source
            .neighbours(id)
            .iter()
            .filter(|n| folded.contains(n))
            .count();
        hydrogens.push(implicit + explicit as i32);
    }
    let mut bonds = HashMap::new();
    let mut axial = false;
    for &id in atoms {
        for &b in &source.atom(id).bonds {
            let bond = source.bond(b);
            if bond.from != id || folded.contains(&bond.from) || folded.contains(&bond.to) {
                continue;
            }
            let (Some(&one), Some(&two)) = (index.get(&bond.from), index.get(&bond.to)) else {
                return Err(Error::new("Bond leaves the structure"));
            };
            let order = match bond.order {
                1 => BondOrder::Single,
                2 => BondOrder::Double,
                3 => BondOrder::Triple,
                4 => BondOrder::Quadruple,
                _ => return Err(Error::new("Unsupported bond order")),
            };
            let added = builder
                .add_bond(one, two, order)
                .map_err(|_| Error::new("Invalid bond"))?;
            bonds.insert(b, added);
            axial |= bond
                .stereo
                .is_some_and(|s| matches!(s.value, BondStereoValue::Right | BondStereoValue::Left));
        }
    }
    for (id, order) in orders {
        builder.set_stereo_neighbor_order(index[&id], order);
    }
    double_bonds(state, frag, &index, &bonds, &mut builder);
    // Write the hydrogen count only where the valence model would differ.
    let molecule = builder.build();
    let differing: Vec<(AtomIdx, u8)> = hydrogens
        .iter()
        .enumerate()
        .filter_map(|(i, &h)| {
            let idx = AtomIdx(i as u32);
            let h = u8::try_from(h).ok()?;
            (implicit_hcount(&molecule, idx) != h).then_some((idx, h))
        })
        .collect();
    let mut builder = MoleculeBuilder::from_molecule(&molecule);
    for (idx, h) in differing {
        builder.set_atom_hydrogen_count(idx, Some(h));
    }
    Ok((builder.build(), axial))
}

/// Plain hydrogen atoms that can be written as a count on their neighbour.
fn foldable_hydrogens(state: &BuildState, atoms: &[AtomId]) -> HashSet<AtomId> {
    let source = &state.mol;
    // A double bond configuration stated against a hydrogen needs the atom.
    let mut needed = HashSet::new();
    for &id in atoms {
        for &b in &source.atom(id).bonds {
            if let Some(stereo) = source.bond(b).stereo {
                needed.extend([stereo.refs[0], stereo.refs[3]]);
            }
        }
    }
    atoms
        .iter()
        .copied()
        .filter(|&id| {
            let a = source.atom(id);
            a.element == 1
                && a.charge == 0
                && a.isotope.is_none()
                && !needed.contains(&id)
                && matches!(a.bonds.as_slice(), &[b] if source.bond(b).order == 1
                    && source.atom(source.bond(b).other(id)).element != 1)
        })
        .collect()
}

fn group_sizes(state: &BuildState, atoms: &[AtomId]) -> HashMap<(u8, u32), usize> {
    let mut sizes = HashMap::new();
    for &id in atoms {
        if let Some(parity) = state.mol.atom(id).parity {
            *sizes
                .entry((parity.group.kind as u8, parity.group.number))
                .or_insert(0) += 1;
        }
    }
    sizes
}

/// The neighbour order and handedness of a parity. A hydrogen written as a
/// count, and a lone pair (named by the centre itself), take the H sentinel.
fn tetrahedron(
    centre: AtomId,
    parity: AtomParity,
    index: &HashMap<AtomId, AtomIdx>,
    folded: &HashSet<AtomId>,
) -> Option<(Vec<u32>, Chirality)> {
    let mut order = Vec::with_capacity(4);
    for r in parity.refs {
        let r = r?;
        if r == centre || folded.contains(&r) {
            order.push(STEREO_H_SENTINEL);
        } else {
            order.push(index.get(&r)?.0);
        }
    }
    // With the refs themselves as the order, parity 1 is `@@`.
    let chirality = if parity.parity > 0 {
        Chirality::Clockwise
    } else {
        Chirality::CounterClockwise
    };
    Some((order, chirality))
}

/// Union-find over bond directions, each known relative to its root.
#[derive(Default)]
struct Directions {
    parent: HashMap<super::chem::BondId, (super::chem::BondId, bool)>,
}

impl Directions {
    /// The root of `bond` and whether `bond` points the other way.
    fn find(&mut self, bond: super::chem::BondId) -> (super::chem::BondId, bool) {
        let (mut at, mut flip) = (bond, false);
        while let Some(&(up, f)) = self.parent.get(&at) {
            flip ^= f;
            at = up;
        }
        if at != bond {
            self.parent.insert(bond, (at, flip));
        }
        (at, flip)
    }

    /// Require `a` and `b` to differ by `flip`; a contradiction is dropped.
    fn relate(&mut self, a: super::chem::BondId, b: super::chem::BondId, flip: bool) {
        let ((ra, fa), (rb, fb)) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent.insert(ra, (rb, fa ^ fb ^ flip));
        }
    }
}

/// `/` and `\\` on the single bonds beside each configured double bond.
fn double_bonds(
    state: &BuildState,
    frag: FragId,
    index: &HashMap<AtomId, AtomIdx>,
    bonds: &HashMap<super::chem::BondId, BondIdx>,
    builder: &mut MoleculeBuilder,
) {
    let source = &state.mol;
    // Directions are those from each bond's `from` atom.
    let mut directions = Directions::default();
    let mut carriers: Vec<super::chem::BondId> = Vec::new();
    // The carriers beside each double bond atom.
    let mut beside: Vec<(AtomId, super::chem::BondId)> = Vec::new();
    for &b in &source.frag(frag).bonds {
        let bond = source.bond(b);
        let Some(stereo) = bond.stereo else {
            continue;
        };
        let trans = match stereo.value {
            BondStereoValue::Trans => true,
            BondStereoValue::Cis => false,
            _ => continue,
        };
        let [x, a1, a2, y] = stereo.refs;
        // The carrier at one end, and how its direction from `from` relates
        // to the direction towards the reference atom's side.
        let carrier = |end: AtomId, other: AtomId, reference: AtomId| {
            let singles: Vec<_> = source
                .atom(end)
                .bonds
                .iter()
                .copied()
                .filter(|c| source.bond(*c).order == 1 && source.bond(*c).other(end) != other)
                .collect();
            let chosen = singles
                .iter()
                .copied()
                .find(|c| carriers.contains(c))
                .or_else(|| {
                    singles
                        .iter()
                        .copied()
                        .find(|&c| source.bond(c).other(end) == reference)
                })
                .or_else(|| singles.first().copied())?;
            let opposite = source.bond(chosen).other(end) != reference;
            Some((chosen, opposite ^ (source.bond(chosen).from != end)))
        };
        let (Some(one), Some(two)) = (carrier(a1, a2, x), carrier(a2, a1, y)) else {
            continue;
        };
        directions.relate(one.0, two.0, trans ^ one.1 ^ two.1);
        for (end, (chosen, _)) in [(a1, one), (a2, two)] {
            if !carriers.contains(&chosen) {
                carriers.push(chosen);
            }
            beside.push((end, chosen));
        }
    }
    // Two carriers on one atom point to opposite sides of the double bond.
    for &(end, one) in &beside {
        for &two in &source.atom(end).bonds {
            if two != one && carriers.contains(&two) && source.bond(two).order == 1 {
                let flip = (source.bond(one).from != end) ^ (source.bond(two).from != end);
                directions.relate(one, two, !flip);
            }
        }
    }
    for b in carriers {
        let (_, up) = directions.find(b);
        let from = source.bond(b).from;
        let (Some(&bond), Some(&anchor)) = (bonds.get(&b), index.get(&from)) else {
            continue;
        };
        let direction = if up { BondOrder::Up } else { BondOrder::Down };
        builder.set_bond_direction(bond, direction);
        builder.set_bond_direction_anchor(bond, anchor);
    }
}
