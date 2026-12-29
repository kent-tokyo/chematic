//! `chematic-iupac` — local IUPAC name generation, no network required.
//!
//! Supports:
//! - Linear alkanes and cycloalkanes
//! - Alkenes (`-ene`) and alkynes (`-yne`) with one unsaturation
//! - Simple derivatives: alcohols (`-ol`), amines (`-amine`), aldehydes (`-al`),
//!   ketones (`-one` with position locant), carboxylic acids (`-oic acid`)
//! - Esters (`alkyl alkanoate`) — linear, primary esters
//! - Primary/secondary amides (`-anamide`)
//! - Halogen substituents: fluoro-, chloro-, bromo-, iodo-
//! - Common aromatic heterocycles: benzene, pyridine, furan, thiophene,
//!   pyrrole, imidazole, pyrimidine
//!
//! - A general fallback namer (one benzene ring plus saturated chains):
//!   acid/amide/alcohol/amine parents, compound substituent prefixes,
//!   N-substituted amides, esters, urea and 1:1 salts
//!
//! Fused and heterocyclic polycyclic systems, isotopes, radicals and other
//! structures outside the above scope return [`IupacError::NotSupported`].
//! Stereo descriptors are added by `chematic_chem::iupac_name_stereo`.
//!
//! [`parse_name`] reads the other way, from a name to a structure.

#![forbid(unsafe_code)]

use chematic_core::{AtomIdx, BondOrder, Molecule};
use std::cell::RefCell;
use std::collections::HashSet;

mod acyclic;
mod general;
mod helpers;
mod heteroatoms;
/// Work in progress: the port of OPSIN. Not a public interface.
#[doc(hidden)]
pub mod opsin;
mod oxygen;
mod parse;
mod rings;
mod systematic;
#[cfg(test)]
mod tests;

use helpers::atoms_of;
pub use parse::{NameError, NameErrorKind, parse_name, parse_name_systematic};

// ---------------------------------------------------------------------------
// Public error type
// ---------------------------------------------------------------------------

/// Error returned by [`name`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum IupacError {
    /// The molecule contains no atoms.
    Empty,
    /// The molecule is outside the supported naming scope.
    NotSupported,
}

impl core::fmt::Display for IupacError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Empty => write!(f, "empty molecule"),
            Self::NotSupported => write!(f, "IUPAC name not supported for this structure"),
        }
    }
}

impl std::error::Error for IupacError {}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Generate a local IUPAC name for `mol`.
///
/// Returns `Err(IupacError::NotSupported)` for structures outside the current
/// scope (polycyclic systems, multi-functional groups, stereocenters, etc.).
pub fn name(mol: &Molecule) -> Result<String, IupacError> {
    if mol.atom_count() == 0 {
        return Err(IupacError::Empty);
    }
    Namer::new(mol).name()
}

/// A generated name together with the parent-chain numbering behind it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NumberedName {
    /// The same name [`name`] returns.
    pub name: String,
    /// Parent-chain atoms in locant order (`chain[0]` has locant 1), one entry
    /// per numbering direction the naming rules leave equally valid. Empty when
    /// the namer that produced `name` does not report its numbering.
    pub numberings: Vec<Vec<AtomIdx>>,
}

/// Generate a local IUPAC name for `mol` and report the parent-chain
/// numbering it uses, so callers can attach locants to other atoms (for
/// example CIP stereodescriptors) consistently with the name.
///
/// Returns the same errors as [`name`].
pub fn name_with_numbering(mol: &Molecule) -> Result<NumberedName, IupacError> {
    if mol.atom_count() == 0 {
        return Err(IupacError::Empty);
    }
    let namer = Namer::new(mol);
    let name = namer.name()?;
    Ok(NumberedName {
        name,
        numberings: namer.numberings.into_inner(),
    })
}

// ---------------------------------------------------------------------------
// Internal namer
//
// Compound-class handlers live in sibling modules (rings/oxygen/heteroatoms/
// acyclic), each contributing an `impl<'a> Namer<'a> { ... }` block — legal
// since Rust allows multiple inherent impl blocks for the same type across
// files within one crate, and since those modules are descendants of the
// crate root they can see this private `Namer` struct.
// ---------------------------------------------------------------------------

/// Longest carbon count the stem tables spell (icosane).
pub(crate) const MAX_CARBONS: usize = 20;

struct Namer<'a> {
    mol: &'a Molecule,
    /// Parent-chain numberings recorded by the namer that produced the name.
    numberings: RefCell<Vec<Vec<AtomIdx>>>,
}

impl<'a> Namer<'a> {
    fn new(mol: &'a Molecule) -> Self {
        Self {
            mol,
            numberings: RefCell::new(Vec::new()),
        }
    }

    /// Record the chosen parent-chain numbering: `chain` in forward order,
    /// plus whether the forward and/or reversed direction is used.
    fn record_numbering(&self, chain: &[AtomIdx], forward: bool, reverse: bool) {
        let mut numberings = self.numberings.borrow_mut();
        numberings.clear();
        if forward {
            numberings.push(chain.to_vec());
        }
        if reverse {
            numberings.push(chain.iter().rev().copied().collect());
        }
    }

    /// Record several equally valid parent-chain numberings at once.
    fn record_numberings(&self, chains: &[Vec<AtomIdx>]) {
        *self.numberings.borrow_mut() = chains.to_vec();
    }

    fn name(&self) -> Result<String, IupacError> {
        let mol = self.mol;
        // Isotopes, radicals, dummy atoms and charges (outside a 1:1 salt)
        // have no place in these names; refusing beats a name that drops
        // them (`[O-]c1ccccc1` is not "phenol").
        let mut heavy = 0;
        for (i, a) in mol.atoms() {
            let an = a.element.atomic_number();
            if a.wildcard || an == 0 || a.isotope.is_some() {
                return Err(IupacError::NotSupported);
            }
            if an != 1 {
                heavy += 1;
                // Atoms above their standard valence (`CS(C)(C)(C)C`) or,
                // for bracketed aromatic carbon, radicals (`[c]1ccccc1`).
                let bonds: u32 = mol
                    .neighbors(i)
                    .map(|(_, b)| match mol.bond(b).order {
                        BondOrder::Double => 2,
                        BondOrder::Triple => 3,
                        _ => 1,
                    })
                    .sum::<u32>()
                    + u32::from(chematic_core::implicit_hcount(mol, i));
                let standard = match an {
                    6 => 4,
                    7 => 3,
                    8 | 16 => 2,
                    9 | 17 | 35 | 53 => 1,
                    _ => u32::MAX,
                };
                if a.charge == 0 && !a.aromatic && bonds > standard {
                    return Err(IupacError::NotSupported);
                }
                if a.aromatic && an == 6 && a.hydrogen_count.is_some() {
                    let degree = mol.neighbors(i).count() as u32;
                    if degree + u32::from(chematic_core::implicit_hcount(mol, i)) != 3 {
                        return Err(IupacError::NotSupported);
                    }
                }
                if !a.aromatic
                    && a.charge == 0
                    && a.hydrogen_count
                        .is_some_and(|h| h != chematic_core::valence_inferred_hcount(mol, i))
                {
                    return Err(IupacError::NotSupported);
                }
            }
        }
        if heavy == 0 {
            return Err(IupacError::NotSupported);
        }
        let components = helpers::count_components(mol);
        if components == 2 {
            return general::name_salt(mol);
        }
        if mol.atoms().any(|(_, a)| a.charge != 0) {
            return Err(IupacError::NotSupported);
        }
        match self.name_specific() {
            Err(IupacError::NotSupported) => {
                // Fall back to the general namer (issue #1907); it never
                // overrides a name the specific namers give.
                self.numberings.borrow_mut().clear();
                let general = general::General::new(self, false).and_then(|namer| namer.name());
                match general {
                    Err(IupacError::NotSupported) => {
                        systematic::name(mol).ok_or(IupacError::NotSupported)
                    }
                    other => other,
                }
            }
            other => other,
        }
    }

    fn name_specific(&self) -> Result<String, IupacError> {
        let mol = self.mol;

        if helpers::count_components(mol) != 1 {
            return Err(IupacError::NotSupported);
        }

        let rings = chematic_perception::find_sssr(mol);
        let ring_atoms: HashSet<AtomIdx> = rings
            .rings()
            .iter()
            .flat_map(|r| r.iter().copied())
            .collect();

        let carbons: Vec<AtomIdx> = atoms_of(mol, 6);
        if carbons.len() > MAX_CARBONS {
            return Err(IupacError::NotSupported);
        }
        let o_atoms: Vec<AtomIdx> = atoms_of(mol, 8);
        let n_atoms: Vec<AtomIdx> = atoms_of(mol, 7);
        let s_atoms: Vec<AtomIdx> = atoms_of(mol, 16);
        let halogens: Vec<AtomIdx> = mol
            .atoms()
            .filter(|(_, a)| matches!(a.element.atomic_number(), 9 | 17 | 35 | 53))
            .map(|(i, _)| i)
            .collect();

        // Reject elements outside C, H, N, O, S, halogens.
        let het_elements: HashSet<u8> = mol
            .atoms()
            .filter(|(_, a)| {
                let an = a.element.atomic_number();
                an != 6 && an != 1
            })
            .map(|(_, a)| a.element.atomic_number())
            .collect();
        if het_elements
            .iter()
            .any(|&an| !matches!(an, 7 | 8 | 9 | 16 | 17 | 35 | 53))
        {
            return Err(IupacError::NotSupported);
        }

        if !ring_atoms.is_empty() {
            return self.name_cyclic(
                rings.rings().len(),
                &ring_atoms,
                &carbons,
                &o_atoms,
                &het_elements,
            );
        }
        self.name_acyclic(
            &carbons,
            &o_atoms,
            &n_atoms,
            &s_atoms,
            &halogens,
            &het_elements,
        )
    }

    /// Dispatch a molecule with at least one ring to the ring namers.
    fn name_cyclic(
        &self,
        ring_count: usize,
        ring_atoms: &HashSet<AtomIdx>,
        carbons: &[AtomIdx],
        o_atoms: &[AtomIdx],
        het_elements: &HashSet<u8>,
    ) -> Result<String, IupacError> {
        let mol = self.mol;
        let any_aromatic = ring_atoms.iter().any(|&i| mol.atom(i).aromatic);
        if any_aromatic {
            return self.name_aromatic_ring(ring_atoms);
        }
        // The non-aromatic ring namers below only spell saturated parents
        // (cycloalkane, cycloalkanol, azacycles, spiro/bicyclo alkanes).
        // A C=C or C=O anywhere would be silently dropped from the name.
        if mol.bonds().any(|(_, b)| b.order != BondOrder::Single) {
            return Err(IupacError::NotSupported);
        }
        let only_oxygen = het_elements.len() == 1 && het_elements.contains(&8);
        let only_nitrogen = het_elements.len() == 1 && het_elements.contains(&7);
        let n_and_o =
            het_elements.len() == 2 && het_elements.contains(&7) && het_elements.contains(&8);
        // Non-aromatic ring: supported heteroatom patterns only.
        if !het_elements.is_empty() && !only_oxygen && !only_nitrogen && !n_and_o {
            return Err(IupacError::NotSupported);
        }
        // The heteroatom ring namers below are monocyclic only.
        if !het_elements.is_empty() && ring_count != 1 {
            return Err(IupacError::NotSupported);
        }
        if only_oxygen {
            return self.name_cycloalkanol(ring_atoms, carbons, o_atoms);
        }
        if only_nitrogen {
            return self.name_aza_ring(ring_atoms);
        }
        if n_and_o {
            return self.name_oxaaza_ring(ring_atoms);
        }
        // Check for spiro / bridged polycyclic systems (all-carbon only).
        if het_elements.is_empty()
            && let Ok(name) = self.name_polycyclic(ring_atoms, carbons)
        {
            return Ok(name);
        }
        // Fused and other polycyclic skeletons have no namer: the
        // monocyclic namer would call decalin "cyclodecane".
        if ring_count != 1 {
            return Err(IupacError::NotSupported);
        }
        self.name_cycloalkane(ring_atoms, carbons)
    }

    /// Dispatch an acyclic molecule on its heteroatom composition.
    fn name_acyclic(
        &self,
        carbons: &[AtomIdx],
        o_atoms: &[AtomIdx],
        n_atoms: &[AtomIdx],
        s_atoms: &[AtomIdx],
        halogens: &[AtomIdx],
        het_elements: &HashSet<u8>,
    ) -> Result<String, IupacError> {
        let mol = self.mol;
        // The acyclic heteroatom namers spell saturated carbon skeletons only;
        // an enol such as `OC=C` would otherwise come out as "ethanol".
        if !het_elements.is_empty()
            && mol.bonds().any(|(_, b)| {
                b.order != BondOrder::Single
                    && mol.atom(b.atom1).element.atomic_number() == 6
                    && mol.atom(b.atom2).element.atomic_number() == 6
            })
        {
            return Err(IupacError::NotSupported);
        }

        // Acyclic dispatch on heteroatom composition.
        match (o_atoms.len(), n_atoms.len(), s_atoms.len(), halogens.len()) {
            (0, 0, 0, 0) => self.name_acyclic_hydrocarbon(carbons),
            (1, 0, 0, 0) => self.name_one_oxygen(carbons, o_atoms[0]),
            (2, 0, 0, 0) => self.name_two_oxygens(carbons, o_atoms),
            (1, 1, 0, 0) => self.name_amide(carbons, o_atoms[0], n_atoms[0]),
            (0, 1, 0, 0) => {
                // Nitrile (C≡N) takes priority over amine.
                if self.is_nitrile(n_atoms[0]) {
                    self.name_nitrile(carbons, n_atoms[0])
                } else {
                    self.name_amine(carbons, n_atoms[0])
                }
            }
            (0, 0, 1, 0) => {
                if chematic_core::implicit_hcount(self.mol, s_atoms[0]) > 0 {
                    self.name_thiol(carbons, s_atoms[0])
                } else {
                    self.name_sulfide(carbons, s_atoms[0])
                }
            }
            (0, 0, 0, _) if !halogens.is_empty() => {
                if het_elements.len() != 1 {
                    return Err(IupacError::NotSupported);
                }
                let an = het_elements.iter().next().copied().unwrap_or(0);
                let prefix = helpers::halogen_prefix(an).ok_or(IupacError::NotSupported)?;
                self.name_haloalkane(carbons, halogens, prefix)
            }
            _ => Err(IupacError::NotSupported),
        }
    }
}

/// Compiles the Rust examples in this crate's README as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
