//! `Chem.MolFromSmiles(s).GetNumAtoms()` also for ring systems where RDKit
//! falls back to its approximate ring finder.

use chematic_core::Molecule;

use super::super::mol::BondType;
use super::super::{RdkitSmilesError, has_added_hydrogens, parse, rdkit_num_atoms, sanitize};

/// Whether `err` is the refusal for graphs whose smallest set of smallest
/// rings RDKit cannot complete (`FindSSSR` finds fewer rings than the
/// cycle rank of a fragment, RDKit Issue 3514824), so RDKit switches to its
/// approximate ring finder.
fn is_approximate_ring_refusal(err: &RdkitSmilesError) -> bool {
    matches!(err, RdkitSmilesError::Unsupported(what) if what.contains("approximate ring finder"))
}

/// [`rdkit_num_atoms`], extended to Kekulé inputs whose ring system makes
/// RDKit fall back to its approximate ring finder.
///
/// The number of atoms `MolFromSmiles` keeps depends only on which hydrogen
/// atoms `removeHs` drops, and those rules do not read ring information.
/// Ring perception matters only for whether sanitization succeeds: for an
/// input without aromatic atoms or bonds, `Kekulize` has nothing to do and
/// aromaticity perception cannot fail, so the result is decided by
/// `cleanUp`, `cleanupOrganometallics` and the strict valence check, which
/// this function runs. Inputs with aromatic atoms or bonds, or with hydrogen
/// atoms added as graph atoms, still need RDKit's ring set and stay refused
/// with the same error as [`rdkit_num_atoms`].
///
/// ```
/// let mol = chematic_smiles::parse("CCO").unwrap();
/// assert_eq!(chematic_smiles::rdkit::rdkit_num_atoms_approx_rings(&mol).unwrap(), 3);
/// ```
pub fn rdkit_num_atoms_approx_rings(mol: &Molecule) -> Result<usize, RdkitSmilesError> {
    match rdkit_num_atoms(mol) {
        Err(err) if is_approximate_ring_refusal(&err) => ring_free_count(mol)?.ok_or(err),
        other => other,
    }
}

/// `Ok(None)` where the ring-free argument does not apply.
fn ring_free_count(mol: &Molecule) -> Result<Option<usize>, RdkitSmilesError> {
    let mut m = parse::from_chematic(mol)?;
    let aromatic = m.atoms.iter().any(|a| a.aromatic)
        || m.bonds
            .iter()
            .any(|b| b.aromatic || b.bt == BondType::Aromatic);
    if aromatic || has_added_hydrogens(mol) {
        return Ok(None);
    }
    let kept = sanitize::remove_hs_with(&mut m, true, false)?;
    sanitize::clean_up(&mut m)?;
    sanitize::clean_up_organometallics(&mut m)?;
    m.update_property_cache(true)?;
    Ok(Some(kept.len()))
}
