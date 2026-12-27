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
    if let Some(pos) = bond_before_branch(smiles) {
        let error = crate::SmilesError::UnexpectedCharacter { pos };
        return Err(ParseRdkitSmilesError::Parse(error));
    }
    let written = parse(&as_rdkit_spells(smiles)).map_err(ParseRdkitSmilesError::Parse)?;
    let (model, _) = rdkit_mol_from_smiles(&written).map_err(ParseRdkitSmilesError::Rdkit)?;
    pdb_read::to_chematic(&model, true).map_err(ParseRdkitSmilesError::Rdkit)
}

/// A bond symbol written before a branch (`CC=(O)C`), which RDKit rejects and
/// [`parse`] lets pass.
fn bond_before_branch(smiles: &str) -> Option<usize> {
    let token = smiles.split_whitespace().next()?;
    token
        .as_bytes()
        .windows(2)
        .position(|w| b"-=#$:/\\~".contains(&w[0]) && w[1] == b'(')
}

/// Two spellings RDKit reads and OpenSMILES does not: a doubled backslash (from
/// an escaped string) is one, and `%(n)` may hold a ring label below 100.
fn as_rdkit_spells(smiles: &str) -> std::borrow::Cow<'_, str> {
    if !smiles.contains("\\\\") && !smiles.contains("%(") {
        return smiles.into();
    }
    let single = smiles.replace("\\\\", "\\");
    let mut parts = single.split("%(");
    let mut out = parts.next().unwrap_or_default().to_string();
    for part in parts {
        let short = part
            .split_once(')')
            .filter(|(n, _)| matches!(n.len(), 1 | 2) && n.bytes().all(|b| b.is_ascii_digit()));
        match short {
            Some((n, rest)) => {
                out.push_str(&format!("%{n:0>2}"));
                out.push_str(rest);
            }
            None => {
                out.push_str("%(");
                out.push_str(part);
            }
        }
    }
    out.into()
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_bond_symbol_before_a_branch_is_rejected() {
        assert!(super::parse_rdkit_smiles("CC=(O)C").is_err());
        assert!(super::parse_rdkit_smiles("CC(=O)C").is_ok());
    }

    #[test]
    fn doubled_backslashes_and_short_bracketed_ring_labels_read_as_in_rdkit() {
        assert_eq!(key("C\\\\C=C/C"), key("C\\C=C/C"));
        assert_eq!(key("C%(1)CCC%(1)"), key("C1CCC1"));
        assert!(parse_rdkit_smiles("C\\\\\\C=C/C").is_err());
    }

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
    fn a_dot_inside_a_branch_starts_a_fragment() {
        assert_eq!(key("C(C.O)C"), key("CCC.O"));
        assert_eq!(key("[C@H](F)(C.O)Cl"), key("[C@H](F)(C)Cl.O"));
        for bad in ["C(.O)C", "C(C.)C"] {
            assert!(parse_rdkit_smiles(bad).is_err(), "{bad}");
        }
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

    #[test]
    fn percent_ring_labels_of_any_length_are_read() {
        for smiles in [
            "C%(1)CCCC%(1)",
            "C%(100)CCCC%(100)",
            "C%(1)CCC%(100)C%(1)C%(100)",
        ] {
            let mol = parse_rdkit_smiles(smiles).unwrap();
            assert!(mol.bond_count() >= mol.atom_count(), "{smiles}");
        }
    }
}
