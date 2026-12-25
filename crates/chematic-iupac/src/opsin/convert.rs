//! A name to a molecule, trying the parses as `NameToStructure` does.

use chematic_core::implicit_hcount;
use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};

use super::Error;
use super::build_state::BuildState;
use super::chem::FragId;
use super::component_generator;
use super::parser::parse;
use super::tree::Tree;

/// The structure read from a name.
#[derive(Clone)]
pub struct Reading {
    pub molecule: Molecule,
    /// Reasons the name may not mean only this structure.
    pub warnings: Vec<String>,
    /// The name states stereochemistry, which `molecule` does not carry yet.
    pub stereo_ignored: bool,
}

/// Read `name` by OPSIN's rules. Stereochemistry is not yet applied.
pub fn read(name: &str) -> Result<Reading, Error> {
    let mut first_with_warnings = None;
    let mut failure = None;
    for tree in parse(name)? {
        match read_parse(tree) {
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

fn read_parse(mut tree: Tree) -> Result<Reading, Error> {
    component_generator::process_parse(&mut tree).map_err(|e| Error::new(e.to_string()))?;
    let mut state = BuildState::new(tree);
    state.process_parse()?;
    let (frag, stereo_ignored) = state.build_fragment()?;
    Ok(Reading {
        molecule: molecule(&state, frag)?,
        warnings: state.warnings.iter().map(|w| w.message.clone()).collect(),
        stereo_ignored,
    })
}

fn molecule(state: &BuildState, frag: FragId) -> Result<Molecule, Error> {
    let source = &state.mol;
    let atoms = &source.frag(frag).atoms;
    let mut builder = MoleculeBuilder::with_capacity(atoms.len(), atoms.len() + 4);
    let mut index = std::collections::HashMap::with_capacity(atoms.len());
    let mut hydrogens = Vec::with_capacity(atoms.len());
    let too_big = || Error::new("Value out of range in structure");
    for &id in atoms {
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
        index.insert(id, builder.add_atom(atom));
        hydrogens.push(if a.implicit_hydrogen_allowed {
            (source.valency(id, true) - source.incoming_valency(id) - a.out_valency).max(0)
        } else {
            0
        });
    }
    for &id in atoms {
        for &b in &source.atom(id).bonds {
            let bond = source.bond(b);
            if bond.from != id {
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
            builder
                .add_bond(one, two, order)
                .map_err(|_| Error::new("Invalid bond"))?;
        }
    }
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
    Ok(builder.build())
}
