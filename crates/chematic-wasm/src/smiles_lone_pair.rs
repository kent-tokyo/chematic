//! One SMILES reader for each reading of `@` at a centre with a lone pair.

use crate::{MolHandle, enforce_wasm_input_len, enforce_wasm_molecule_size};
use wasm_bindgen::prelude::*;

/// Parse a SMILES string, reading `@` and `@@` at a centre with a lone pair
/// (three ligands, no hydrogen: S, P, Se, As, N) like RDKit.
///
/// Same as `parse_smiles`; the name states the choice.
#[wasm_bindgen]
pub fn parse_smiles_lone_pair_rdkit(s: &str) -> Result<MolHandle, JsValue> {
    read(s, chematic_smiles::parse_lone_pair_rdkit)
}

/// Parse a SMILES string, reading `@` and `@@` at a centre with a lone pair as
/// if the lone pair were a hydrogen written in the bracket, like Open Babel,
/// Indigo and CDK.
///
/// Two kinds of centre come out as the mirror image of `parse_smiles`: one
/// written first (`[S@](=O)(C)CC`), and one with single bonds only and exactly
/// one ring-closure digit (`CC1CC[S@+]1[O-]`).
#[wasm_bindgen]
pub fn parse_smiles_lone_pair_as_hydrogen(s: &str) -> Result<MolHandle, JsValue> {
    read(s, chematic_smiles::parse_lone_pair_as_hydrogen)
}

fn read(
    s: &str,
    parse: fn(&str) -> Result<chematic_core::Molecule, chematic_smiles::SmilesError>,
) -> Result<MolHandle, JsValue> {
    enforce_wasm_input_len("smiles", s)?;
    let mol = parse(s).map_err(|e| JsValue::from_str(&e.to_string()))?;
    enforce_wasm_molecule_size(&mol)?;
    Ok(MolHandle {
        inner: std::rc::Rc::new(mol),
    })
}
