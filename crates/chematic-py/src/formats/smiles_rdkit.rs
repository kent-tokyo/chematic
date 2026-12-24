//! The RDKit-equivalent SMILES reader.

use super::serialized_input::serialized_text;
use crate::Mol;
use pyo3::prelude::*;

/// Parse a SMILES string the way RDKit's ``Chem.MolFromSmiles`` reads it.
///
/// :func:`from_smiles` keeps the molecule as written, so hydrogens written as
/// atoms (``[H]C``) stay atoms and SMARTS matching and canonical SMILES answer
/// for that graph. This reader removes them, perceives aromaticity and drops
/// stereo marks that encode nothing, so results compare directly with RDKit's.
/// Atoms are in RDKit's order.
///
/// Raises :class:`ChematicInputError` with ``code`` ``"smiles_parse"`` on
/// invalid SMILES, ``"smiles_sanitization"`` where RDKit's sanitization
/// rejects the molecule and ``"smiles_rdkit_unsupported"`` where the RDKit
/// model cannot represent it.
#[pyfunction]
pub(super) fn from_smiles_rdkit(
    #[pyo3(from_py_with = serialized_text)] smiles: &str,
) -> PyResult<Mol> {
    use chematic_smiles::{ParseRdkitSmilesError as E, RdkitSmilesError};
    chematic_smiles::parse_rdkit_smiles(smiles)
        .map(Mol::from_smiles_parsed)
        .map_err(|e| {
            let (category, code) = match &e {
                E::Rdkit(RdkitSmilesError::Sanitization(_)) => ("malformed", "smiles_sanitization"),
                E::Rdkit(RdkitSmilesError::Unsupported(_)) => {
                    ("unsupported", "smiles_rdkit_unsupported")
                }
                _ => ("malformed", "smiles_parse"),
            };
            crate::errors::input_error(category, code, "smiles", e.to_string())
        })
}
