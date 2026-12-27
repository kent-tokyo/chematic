//! Graphs, elements and coordinates of hub structures, as writers need them.

use std::borrow::Cow;

use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};

use super::{HubOptions, HubStructure};

#[path = "bonds.rs"]
mod bonds;
#[cfg(feature = "crystal")]
pub(crate) use bonds::{MIN_BOND, max_bonds};
#[path = "residues.rs"]
pub(in crate::hub) mod residues;
use super::HubResidueAtom;

/// Return the first atom map that cannot fit the V2000 fixed-width field.
pub(super) fn oversized_v2000_atom_map(mol: &Molecule) -> Option<u16> {
    mol.atoms()
        .filter_map(|(_, atom)| atom.atom_map)
        .find(|&map| map > 999)
}

/// Element of every atom; refuses dummy atoms.
pub(super) fn elements(s: &HubStructure) -> Result<Vec<Element>, String> {
    s.atomic_numbers
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            Element::from_atomic_number(z)
                .ok_or_else(|| format!("atom {} has no element (atomic number {z})", i + 1))
        })
        .collect()
}

/// 3D coordinates; refuses a structure without them.
pub(super) fn positions(s: &HubStructure) -> Result<&[[f64; 3]], String> {
    match &s.positions {
        Some(p) if p.len() == s.atom_count() => Ok(p),
        Some(p) => Err(format!(
            "{} coordinates for {} atoms",
            p.len(),
            s.atom_count()
        )),
        None => Err("the structure has no coordinates (this format needs 3D coordinates)".into()),
    }
}

/// The perceived graph of a disordered structure, without bonds between
/// atoms of different non-zero parts.
pub(super) fn graph_by_parts(s: &HubStructure, parts: &[i32], tolerance: f64) -> Molecule {
    let elements: Vec<_> = s
        .atomic_numbers
        .iter()
        .map(|&z| Element::from_atomic_number(z))
        .collect();
    let positions = s.positions.as_deref().unwrap_or_default();
    let mut m = bonds::perceive_allowed(&elements, positions, tolerance, |i, j| {
        parts[i] == 0 || parts[j] == 0 || parts[i] == parts[j]
    });
    stereo_from_3d(&mut m, positions);
    m
}

/// The molecular graph: the source graph, else bonds perceived from the
/// coordinates, else atoms without bonds.
pub(super) fn graph<'a>(
    s: &'a HubStructure,
    options: &HubOptions,
) -> Result<Cow<'a, Molecule>, String> {
    if let Some(charges) = &s.formal_charges
        && charges.len() != s.atom_count()
    {
        return Err(format!(
            "{} formal charges for {} atoms",
            charges.len(),
            s.atom_count()
        ));
    }
    if let Some(m) = &s.molecule {
        if s.formal_charges
            .as_ref()
            .is_some_and(|v| v.iter().any(Option::is_some))
        {
            if m.atom_count() != s.atom_count() {
                return Err("molecule and element counts differ".into());
            }
            let mut m = m.clone();
            apply_formal_charges(s, &mut m);
            return Ok(Cow::Owned(m));
        }
        return Ok(Cow::Borrowed(m));
    }
    let elements: Vec<Option<Element>> = s
        .atomic_numbers
        .iter()
        .map(|&z| Element::from_atomic_number(z))
        .collect();
    if options.perceive_bonds
        && let Some(p) = &s.positions
        && p.len() == elements.len()
    {
        let mut m = bonds::perceive(
            &elements,
            p,
            options.bond_tolerance,
            s.implicit_hydrogens,
            s.charge,
            s.residues.as_deref().filter(|r| r.len() == elements.len()),
        );
        apply_formal_charges(s, &mut m);
        if !s.two_dimensional {
            stereo_from_3d(&mut m, p);
        }
        return Ok(Cow::Owned(m));
    }
    let mut builder = MoleculeBuilder::new();
    for e in elements {
        let mut atom = match e {
            Some(e) => Atom::new(e),
            None => {
                let mut a = Atom::new(Element::C);
                a.wildcard = true;
                a
            }
        };
        atom.hydrogen_count = Some(0);
        builder.add_atom(atom);
    }
    let mut molecule = builder.build();
    apply_formal_charges(s, &mut molecule);
    Ok(Cow::Owned(molecule))
}

fn apply_formal_charges(s: &HubStructure, mol: &mut Molecule) {
    if let Some(charges) = &s.formal_charges {
        for (i, charge) in charges.iter().enumerate() {
            if let Some(charge) = charge {
                mol.set_charge(AtomIdx(i as u32), *charge);
            }
        }
    }
}

/// Coordinates for a writer that accepts 2D drawings: the structure's own,
/// else a 2D depiction layout (Å, 1.5 Å bonds). The flag is true for 2D.
pub(super) fn positions_or_layout(
    s: &HubStructure,
    molecule: &Molecule,
) -> Result<(Vec<[f64; 3]>, bool), String> {
    if s.positions.is_some() {
        return Ok((positions(s)?.to_vec(), s.two_dimensional));
    }
    let layout = chematic_depict::compute_layout(molecule);
    let scale = 1.5 / chematic_depict::BOND_LEN;
    Ok((
        layout
            .coords
            .iter()
            .map(|p| [p.x * scale, -p.y * scale, 0.0])
            .collect(),
        true,
    ))
}

pub(super) fn tuples3(p: &[[f64; 3]]) -> Vec<(f64, f64, f64)> {
    p.iter().map(|q| (q[0], q[1], q[2])).collect()
}

pub(super) fn tuples2(p: &[[f64; 3]]) -> Vec<(f64, f64)> {
    p.iter().map(|q| (q[0], q[1])).collect()
}

pub(super) fn coords3d(p: &[[f64; 3]]) -> chematic_core::Coords3D {
    chematic_core::Coords3D {
        points: p
            .iter()
            .map(|q| chematic_core::Point3::new(q[0], q[1], q[2]))
            .collect(),
    }
}

pub(super) fn arrays(p: &[(f64, f64, f64)]) -> Vec<[f64; 3]> {
    p.iter().map(|&(x, y, z)| [x, y, z]).collect()
}

/// Bond orders and charges for one molecule given by 3D coordinates and a
/// known connectivity (the same perception the hub applies to
/// coordinate-only formats). Used by [`crate::cif_molecules`] for molecules
/// completed across cell boundaries.
#[cfg(feature = "crystal")]
pub(crate) fn perceive_bonded_3d(
    elements: &[Element],
    positions: &[[f64; 3]],
    neighbors: Vec<Vec<usize>>,
    may_omit_hydrogens: bool,
    total_charge: Option<i32>,
) -> Molecule {
    let elements: Vec<Option<Element>> = elements.iter().map(|&e| Some(e)).collect();
    bonds::perceive_bonded(
        &elements,
        positions,
        neighbors,
        may_omit_hydrogens,
        total_charge,
    )
}

/// Tetrahedral and double-bond stereo of a perceived molecule from its 3D
/// coordinates, as the hub assigns it.
pub(crate) fn stereo_from_3d(m: &mut Molecule, positions: &[[f64; 3]]) {
    crate::mol2000::perceive_unmarked_3d_stereo(m, positions, &Default::default());
    super::read_more::clear_invertible_nitrogens(m);
}

/// The double bonds that may carry E/Z: not in a ring of fewer than eight
/// atoms, where the geometry is fixed.
pub(super) fn stereo_double_bonds(m: &Molecule) -> Vec<(AtomIdx, AtomIdx)> {
    let rings = chematic_perception::find_sssr_shared(m);
    let fixed = |a: AtomIdx, b: AtomIdx| {
        rings
            .rings()
            .iter()
            .any(|r| r.len() < 8 && r.contains(&a) && r.contains(&b))
    };
    m.bonds()
        .filter(|(_, b)| b.order == BondOrder::Double && !fixed(b.atom1, b.atom2))
        .map(|(_, b)| (b.atom1, b.atom2))
        .collect()
}
