//! One-call reading of a SMILES string the way RDKit reads it.

use super::{
    RdkitSmilesError, atropisomer, has_added_hydrogens, mol, parse as rdkit_parse, pdb_read,
    sanitize, stereo,
};
use crate::{SmilesError, parse};
use chematic_core::Molecule;

/// Why [`parse_rdkit_smiles`] returned no molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ParseRdkitSmilesError {
    /// The string is not valid SMILES.
    Parse(SmilesError),
    /// RDKit's sanitization rejects the molecule, or the RDKit port cannot
    /// model it.
    Rdkit(RdkitSmilesError),
}

impl core::fmt::Display for ParseRdkitSmilesError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Parse(e) => e.fmt(f),
            Self::Rdkit(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for ParseRdkitSmilesError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Parse(e) => Some(e),
            Self::Rdkit(e) => Some(e),
        }
    }
}

/// RDKit's molecule for a chematic molecule read from SMILES, with the input
/// atom index of each kept atom's legacy CIP rank.
pub(super) fn rdkit_mol_from_smiles(
    mol: &Molecule,
) -> Result<(mol::Mol, Vec<u32>), RdkitSmilesError> {
    let mut m = rdkit_parse::from_chematic(mol)?;
    let kept = if has_added_hydrogens(mol) {
        sanitize::sanitize_keeping_hs(&mut m)?;
        (0..m.atoms.len()).collect()
    } else {
        sanitize::remove_hs(&mut m, true)?
    };
    let cip = stereo::legacy_stereo_perception(&mut m, true, true);
    atropisomer::tag_atropisomers(&mut m, mol, &kept);
    Ok((m, cip))
}

/// Parse `smiles` into the molecule `Chem.MolFromSmiles` builds.
///
/// [`parse`] keeps the molecule exactly as written: hydrogens written as
/// atoms (`[H]C`) stay atoms, a Kekulé ring stays Kekulé, and a stereo mark
/// that encodes no stereochemistry stays. SMARTS matching and canonical
/// SMILES then answer for that graph, which can differ from RDKit. This
/// function removes those hydrogens, perceives aromaticity and drops the
/// meaningless marks, so results compare directly with RDKit's.
///
/// The atoms are in RDKit's order, so their indices are not those of
/// [`parse`] when hydrogens were removed.
///
/// ```
/// use chematic_smiles::{parse, parse_rdkit_smiles};
///
/// let written = "[H]OC1=CC=CC=C1";
/// assert_eq!(parse(written).unwrap().atom_count(), 8);
/// assert_eq!(parse_rdkit_smiles(written).unwrap().atom_count(), 7);
/// ```
pub fn parse_rdkit_smiles(smiles: &str) -> Result<Molecule, ParseRdkitSmilesError> {
    let written = parse(smiles).map_err(ParseRdkitSmilesError::Parse)?;
    let (model, _) = rdkit_mol_from_smiles(&written).map_err(ParseRdkitSmilesError::Rdkit)?;
    pdb_read::to_chematic(&model, true).map_err(ParseRdkitSmilesError::Rdkit)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::canonical_smiles;

    fn key(smiles: &str) -> String {
        canonical_smiles(&parse_rdkit_smiles(smiles).unwrap())
    }

    #[test]
    fn spellings_of_one_molecule_give_one_key() {
        // Kekulé, explicit hydrogen, and a mark that encodes nothing.
        assert_eq!(key("[H]OC1=CC=CC=C1"), key("Oc1ccccc1"));
        assert_eq!(key("CC(=C/CO)\\C"), key("CC(=CCO)C"));
    }

    #[test]
    fn declared_stereochemistry_is_kept() {
        assert_ne!(key("C/C=C/C(=O)O"), key("C/C=C\\C(=O)O"));
        assert_ne!(key("C[C@H](N)C(=O)O"), key("C[C@@H](N)C(=O)O"));
    }

    #[test]
    fn errors_say_which_step_refused() {
        let parse_error = parse_rdkit_smiles("C1CC").err().expect("unclosed ring");
        assert!(matches!(parse_error, ParseRdkitSmilesError::Parse(_)));
        assert!(!parse_error.to_string().is_empty());
        let rdkit_error = parse_rdkit_smiles("c1cccc1").err().expect("unkekulizable");
        assert!(matches!(rdkit_error, ParseRdkitSmilesError::Rdkit(_)));
        assert!(std::error::Error::source(&rdkit_error).is_some());
        assert!(rdkit_error.to_string().contains("RDKit"));
        assert!(std::error::Error::source(&parse_error).is_some());
    }

    #[test]
    fn implicit_hydrogens_come_back_after_an_edit() {
        // The exocyclic carbon loses its methyl group in the scaffold.
        for smiles in ["CC=C1CCCCC1", "CC(=O)C=C1CCCCC1"] {
            let mol = parse_rdkit_smiles(smiles).unwrap();
            assert_eq!(crate::rdkit_murcko_scaffold(&mol).unwrap(), "C=C1CCCCC1");
        }
        // A bracket atom keeps the count written on it.
        let mol = parse_rdkit_smiles("c1cc[nH]c1").unwrap();
        assert!(mol.atoms().any(|(_, a)| a.hydrogen_count == Some(1)));
    }
}
