//! The two readings of `@` and `@@` at a centre with a lone pair.
//!
//! OpenSMILES does not say where the lone pair of `[S@](=O)(C)CC` stands among
//! the ligands, and toolkits differ. [`super::parse`] reads such a centre like
//! RDKit; the functions here name each reading.

use chematic_core::{AtomIdx, BondOrder, Chirality, Molecule, implicit_hcount};

use super::{SmilesParseLimits, parse_checked};
use crate::error::SmilesError;

/// How `@` and `@@` are read at a centre with three ligands and a lone pair.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum LonePairReading {
    /// RDKit's: the lone pair is the second ligand of a centre written first,
    /// and a centre with single bonds only and exactly one ring-closure digit
    /// reads the opposite of its tag.
    Rdkit,
    /// The lone pair stands where a hydrogen written in the bracket would.
    AsHydrogen,
}

/// Parse a SMILES string, reading `@` and `@@` at a lone-pair centre (three
/// ligands, no hydrogen: S, P, Se, As, N) like RDKit.
///
/// This is what [`crate::parse`] does; the name states the choice. See
/// [`parse_lone_pair_as_hydrogen`] for the other reading.
pub fn parse_lone_pair_rdkit(input: &str) -> Result<Molecule, SmilesError> {
    super::parse(input)
}

/// Parse a SMILES string, reading `@` and `@@` at a lone-pair centre as if the
/// lone pair were a hydrogen written in the bracket: `[S@](=O)(C)CC` like
/// `[C@H](O)(C)CC`.
///
/// Open Babel, Indigo and CDK read these centres this way. The result differs
/// from [`crate::parse`] (RDKit's reading) at two kinds of centre, which come
/// out as the mirror image:
///
/// - one written first in the string or in its component: `[S@](=O)(C)CC`;
/// - one with single bonds only and exactly one ring-closure digit:
///   `CC1CC[S@+]1[O-]`.
///
/// A centre to which both apply reads the same in both functions, and so does
/// every other spelling, such as `C[S@](=O)CC`. Use it for SMILES that one of
/// those toolkits wrote. Writers are not affected: chematic always writes
/// SMILES for RDKit's reading.
pub fn parse_lone_pair_as_hydrogen(input: &str) -> Result<Molecule, SmilesError> {
    parse_checked(
        input,
        &SmilesParseLimits::default(),
        true,
        LonePairReading::AsHydrogen,
    )
}

/// Mirror the centres that the hydrogen-like reading reads differently from
/// RDKit's.
pub(super) fn read_lone_pairs_as_hydrogen(
    molecule: &mut Molecule,
    tagged_atoms: &[AtomIdx],
    fragment_starts: &[AtomIdx],
) {
    for &center in tagged_atoms {
        let mirrored = match molecule.atom(center).chirality {
            Chirality::Clockwise => Chirality::CounterClockwise,
            Chirality::CounterClockwise => Chirality::Clockwise,
            _ => continue,
        };
        if molecule.degree(center) != 3 || implicit_hcount(molecule, center) != 0 {
            continue;
        }
        let written_first = fragment_starts.contains(&center);
        if written_first != rdkit_inverts_ring_tag(molecule, center) {
            molecule.set_chirality(center, mirrored);
        }
    }
}

/// Whether RDKit reads the opposite of the tag because of one ring-closure
/// digit.
fn rdkit_inverts_ring_tag(molecule: &Molecule, center: AtomIdx) -> bool {
    let heavy = matches!(
        molecule.atom(center).element.atomic_number(),
        15 | 16 | 33 | 34
    );
    molecule.smiles_ring_closure_count(center) == 1
        && (molecule.has_smiles_trivalent_nitrogen_parity(center)
            || heavy
                && molecule.neighbors(center).all(|(_, bond)| {
                    matches!(
                        molecule.bond(bond).order,
                        BondOrder::Single | BondOrder::Up | BondOrder::Down
                    )
                }))
}
