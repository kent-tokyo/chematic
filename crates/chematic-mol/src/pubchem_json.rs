//! PubChem compound JSON (`PC_Compounds`, Open Babel's `pcjson`), read.
//!
//! PubChem serves compound records as JSON in two spellings: enum codes as
//! numbers (`"element": [8, 6]`, `"order": [1, 2]`, `"type": [1, 5, 255]`)
//! or as names (`"element": ["o", "c"]`, `"order": ["single", "double"]`,
//! `"type": ["twod", "computed"]`). Both read. Each compound keeps its
//! source object verbatim ([`PubchemCompound::source`]) next to what is
//! interpreted: the CID, atoms (element, formal charge, isotope, radical),
//! bonds with orders, total charge and every conformer of every coordinate
//! set (2D or 3D). [`PubchemCompound::to_molecule`] builds a chematic
//! molecule from the atoms and bonds; stereo blocks are kept in the source
//! but not applied.

use chematic_core::{Atom, BondOrder, Element, Molecule, MoleculeBuilder};
use serde::{Deserialize, Serialize};

#[path = "pubchem_json/parse.rs"]
mod parse;
mod writer;
pub use writer::write_pubchem_json;
#[cfg(test)]
#[path = "pubchem_json/tests.rs"]
mod tests;

pub use parse::{parse_pubchem_json, parse_pubchem_json_with_limits};

/// Size limits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PubchemJsonLimits {
    pub max_input_bytes: usize,
    pub max_compounds: usize,
    pub max_atoms: usize,
}

impl Default for PubchemJsonLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 << 20,
            max_compounds: 1_000_000,
            max_atoms: 10_000_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PubchemAtom {
    pub aid: u32,
    /// Atomic number; `None` for PubChem's lone pair, R group, dummy and
    /// any-atom codes (252-255, `lp`, `r`, `d`, `a`).
    pub atomic_number: Option<u8>,
    pub charge: i32,
    pub isotope: Option<u32>,
    /// PubChem radical code (1 singlet, 2 doublet, 3 triplet, …).
    pub radical: Option<u32>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PubchemBond {
    pub aid1: u32,
    pub aid2: u32,
    /// PubChem order code: 1 single, 2 double, 3 triple, 4 quadruple,
    /// 5 dative, 6 complex, 7 ionic, 255 unknown.
    pub order: u32,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PubchemConformer {
    /// True for a 2D set (`twod`, type code 1), false for 3D.
    pub two_d: bool,
    /// Per atom, in `atoms` order; z is 0 for 2D sets.
    pub positions: Vec<[f64; 3]>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PubchemCompound {
    pub cid: Option<u64>,
    pub atoms: Vec<PubchemAtom>,
    pub bonds: Vec<PubchemBond>,
    /// The record's `charge` field.
    pub total_charge: Option<i64>,
    pub conformers: Vec<PubchemConformer>,
    /// The compound object as read (stereo, props, counts, styles…).
    pub source: serde_json::Value,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PubchemJsonError {
    /// 0-based compound index, if the error is inside one.
    pub compound: Option<usize>,
    pub message: String,
}

impl std::fmt::Display for PubchemJsonError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.compound {
            Some(k) => write!(f, "PubChem JSON compound {k}: {}", self.message),
            None => write!(f, "PubChem JSON: {}", self.message),
        }
    }
}

impl std::error::Error for PubchemJsonError {}

pub(crate) fn error(compound: Option<usize>, message: impl Into<String>) -> PubchemJsonError {
    PubchemJsonError {
        compound,
        message: message.into(),
    }
}

fn bond_order(code: u32) -> Option<BondOrder> {
    Some(match code {
        1 => BondOrder::Single,
        2 => BondOrder::Double,
        3 => BondOrder::Triple,
        4 => BondOrder::Quadruple,
        5 => BondOrder::Dative,
        6 | 7 => BondOrder::Zero,
        _ => return None,
    })
}

impl PubchemCompound {
    /// A chematic molecule with the record's atoms (all hydrogens are
    /// explicit atoms, so none are added), formal charges, isotopes and
    /// bonds: single to quadruple as such, dative (5) as dative from
    /// `aid1` to `aid2`, complex (6) and ionic (7) as zero-order bonds.
    /// Atoms without an element become wildcards. Bonds of unknown order
    /// (255) are refused. Stereo is not applied.
    pub fn to_molecule(&self) -> Result<Molecule, PubchemJsonError> {
        let mut builder = MoleculeBuilder::new();
        let mut index = std::collections::HashMap::new();
        for a in &self.atoms {
            let mut atom = match a.atomic_number.and_then(Element::from_atomic_number) {
                Some(e) => Atom::new(e),
                None => Atom::wildcard(),
            };
            atom.charge = i8::try_from(a.charge)
                .map_err(|_| error(None, format!("atom {}: charge out of range", a.aid)))?;
            atom.isotope = a
                .isotope
                .map(|v| u16::try_from(v).map_err(|_| error(None, "isotope out of range")))
                .transpose()?;
            atom.hydrogen_count = Some(0);
            index.insert(a.aid, builder.add_atom(atom));
        }
        for b in &self.bonds {
            let order = bond_order(b.order)
                .ok_or_else(|| error(None, format!("bond order code {} not supported", b.order)))?;
            builder
                .add_bond(index[&b.aid1], index[&b.aid2], order)
                .map_err(|e| error(None, e.to_string()))?;
        }
        Ok(builder.build())
    }

    /// JSON used by the Python and WASM bindings: every field plus
    /// `smiles` (chematic SMILES of [`PubchemCompound::to_molecule`], with
    /// explicit hydrogens; null when it is refused, the reason in
    /// `molecule_error`).
    pub fn to_json(&self) -> serde_json::Value {
        let mut value = serde_json::to_value(self).unwrap_or(serde_json::Value::Null);
        match self.to_molecule() {
            Ok(m) => value["smiles"] = serde_json::json!(chematic_smiles::write(&m)),
            Err(e) => {
                value["smiles"] = serde_json::Value::Null;
                value["molecule_error"] = serde_json::json!(e.message);
            }
        }
        value
    }
}
