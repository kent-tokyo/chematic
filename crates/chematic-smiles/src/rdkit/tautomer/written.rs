//! SMILES of the tautomers already written in one enumeration.
//!
//! Different paths often give molecules that differ only in how their
//! hydrogens are stored (explicit count or implicit valence). The SMILES
//! writer cannot see that difference, so it need not run twice.

use std::collections::HashMap;

use super::super::RdkitSmilesError;
use super::super::mol::{BondStereo, ChiralTag, Mol};
use super::smiles;

/// SMILES by [`key`], for the products of one molecule.
#[derive(Default)]
pub(super) struct Written(HashMap<Vec<u64>, String>);

impl Written {
    /// [`smiles`] of `mol`, a product of the enumeration's input.
    pub(super) fn smiles(
        &mut self,
        mol: &Mol,
        flag_kept: bool,
        connected: bool,
    ) -> Result<String, RdkitSmilesError> {
        let Some(key) = connected.then(|| key(mol)).flatten() else {
            return smiles(mol, flag_kept);
        };
        if let Some(known) = self.0.get(&key) {
            debug_assert_eq!(known, &smiles(mol, flag_kept)?);
            return Ok(known.clone());
        }
        let written = smiles(mol, flag_kept)?;
        self.0.insert(key, written.clone());
        Ok(written)
    }
}

/// Everything the writer reads from a molecule of one fragment, which it
/// writes without perceiving stereo again. Connectivity is that of the
/// enumeration's input and is not included. `None`: not covered here.
fn key(mol: &Mol) -> Option<Vec<u64>> {
    if !mol.stereo_groups.is_empty() || !mol.atropisomers.is_empty() {
        return None;
    }
    let mut key = Vec::with_capacity(3 * mol.atoms.len() + mol.bonds.len());
    for (i, atom) in mol.atoms.iter().enumerate() {
        // The valences as the writer recomputes them.
        let explicit = mol.calc_explicit_valence_value(i, false).ok()?;
        let implicit = mol.implicit_valence_from(i, explicit, false).ok()?;
        let hydrogens = atom.num_explicit_hs + implicit.max(0) as u32;
        let chiral = atom.chiral != ChiralTag::Unspecified;
        let flags = [
            atom.aromatic,
            atom.broken_chirality,
            atom.single_h_query,
            // Aromatic N and P with a stored hydrogen are bracketed.
            atom.aromatic && matches!(atom.anum, 7 | 15) && atom.num_explicit_hs != 0,
            // A hydrogen that counts as a chiral centre's fourth neighbour.
            chiral && (atom.num_explicit_hs == 1 || implicit == 1),
            atom.ring_stereo_atoms.is_some(),
        ]
        .iter()
        .fold(0u64, |bits, &flag| bits << 1 | u64::from(flag));
        key.push(
            u64::from(atom.anum)
                | u64::from(atom.isotope) << 16
                | u64::from(atom.charge as u16) << 32
                | flags << 48,
        );
        key.push(
            u64::from(hydrogens)
                | u64::from((explicit + implicit) as u16) << 16
                | u64::from(atom.radicals as u8) << 32
                | u64::from(atom.chiral.rdkit_value()) << 40
                | u64::from(atom.chiral_perm as u8) << 48,
        );
        key.push(atom.map.map_or(0, |map| 1 + u64::from(map)));
        if let Some(atoms) = &atom.ring_stereo_atoms {
            key.push(atoms.len() as u64);
            key.extend(atoms.iter().map(|&a| a as u64));
        }
    }
    for bond in &mol.bonds {
        // Without extensions the writer ignores "either" double bonds.
        let stereo = match bond.stereo {
            BondStereo::Any => BondStereo::None,
            stereo => stereo,
        };
        key.push(
            bond.bt as u64
                | (bond.dir as u64) << 8
                | (stereo as u64) << 16
                | u64::from(bond.aromatic) << 24
                | u64::from(bond.requested.is_some()) << 25
                | (bond.stereo_atoms.len() as u64) << 32,
        );
        key.extend(bond.stereo_atoms.iter().map(|&a| a as u64));
        if let Some((begin, end, trans)) = bond.requested {
            key.push(begin as u64);
            key.push((end as u64) << 1 | u64::from(trans));
        }
    }
    Some(key)
}

#[cfg(test)]
#[path = "written_tests.rs"]
mod tests;
