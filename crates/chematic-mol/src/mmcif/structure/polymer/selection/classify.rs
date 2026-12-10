//! Residue classification from `_entity.type`, `_entity_poly.type` and,
//! when those categories are absent, deposited component names.

use chematic_core::Element;

use super::super::MmcifMacromolecule;
use crate::MmcifResidue;

/// Broad molecule class of a residue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum MmcifMoleculeKind {
    /// A residue of a polymer entity (protein, nucleic acid, ...).
    Polymer,
    /// A residue of a branched entity (oligosaccharide).
    Branched,
    /// A non-polymer residue other than water or a lone metal ion.
    Ligand,
    Water,
    /// A non-polymer residue whose atoms are all metals.
    MetalIon,
}

impl MmcifMoleculeKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Polymer => "polymer",
            Self::Branched => "branched",
            Self::Ligand => "ligand",
            Self::Water => "water",
            Self::MetalIon => "metal",
        }
    }

    /// Parse the names returned by [`Self::as_str`].
    pub fn parse(name: &str) -> Option<Self> {
        [
            Self::Polymer,
            Self::Branched,
            Self::Ligand,
            Self::Water,
            Self::MetalIon,
        ]
        .into_iter()
        .find(|kind| kind.as_str() == name)
    }
}

/// Polymer class from `_entity_poly.type`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum MmcifPolymerKind {
    /// `polypeptide(L)` or `polypeptide(D)`.
    Protein,
    /// `polydeoxyribonucleotide`.
    Dna,
    /// `polyribonucleotide`.
    Rna,
    /// `polydeoxyribonucleotide/polyribonucleotide hybrid`.
    Hybrid,
    /// Any other or unknown polymer type.
    Other,
}

impl MmcifPolymerKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Protein => "protein",
            Self::Dna => "dna",
            Self::Rna => "rna",
            Self::Hybrid => "hybrid",
            Self::Other => "other",
        }
    }

    /// Parse the names returned by [`Self::as_str`].
    pub fn parse(name: &str) -> Option<Self> {
        [
            Self::Protein,
            Self::Dna,
            Self::Rna,
            Self::Hybrid,
            Self::Other,
        ]
        .into_iter()
        .find(|kind| kind.as_str() == name)
    }

    fn from_entity_poly_type(value: &str) -> Self {
        match value.to_ascii_lowercase().as_str() {
            "polypeptide(l)" | "polypeptide(d)" => Self::Protein,
            "polydeoxyribonucleotide" => Self::Dna,
            "polyribonucleotide" => Self::Rna,
            "polydeoxyribonucleotide/polyribonucleotide hybrid" => Self::Hybrid,
            _ => Self::Other,
        }
    }

    fn from_component(component: Option<&str>) -> Self {
        const AMINO_ACIDS: [&str; 22] = [
            "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS",
            "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "SEC", "PYL",
        ];
        match component {
            Some(name) if AMINO_ACIDS.contains(&name) => Self::Protein,
            Some("DA" | "DC" | "DG" | "DT" | "DI" | "DU") => Self::Dna,
            Some("A" | "C" | "G" | "U" | "I") => Self::Rna,
            _ => Self::Other,
        }
    }
}

const WATER_COMPONENTS: [&str; 4] = ["HOH", "WAT", "DOD", "H2O"];

impl MmcifMacromolecule {
    pub(crate) fn classify(
        &self,
        residue: &MmcifResidue,
    ) -> (MmcifMoleculeKind, Option<MmcifPolymerKind>) {
        let id = &residue.identity;
        let entity = id.entity_id.as_deref().or_else(|| {
            id.label_asym_id
                .as_deref()
                .and_then(|chain| self.registration.chains.get(chain))
                .map(String::as_str)
        });
        let entity_type = entity.and_then(|id| self.registration.entity_types.get(id));
        let poly_type = entity
            .and_then(|id| self.registration.entities.get(id))
            .and_then(|entity| entity.polymer_type.as_deref());
        let component = id.label_comp_id.as_deref().or(id.auth_comp_id.as_deref());
        let kind = match entity_type.map(String::as_str) {
            Some("polymer") => MmcifMoleculeKind::Polymer,
            Some("branched") => MmcifMoleculeKind::Branched,
            Some("water") => MmcifMoleculeKind::Water,
            Some(_) => self.small_molecule_kind(residue, component),
            None if component.is_some_and(|name| WATER_COMPONENTS.contains(&name)) => {
                MmcifMoleculeKind::Water
            }
            None if poly_type.is_some() || id.label_seq_id.is_some() => MmcifMoleculeKind::Polymer,
            None => self.small_molecule_kind(residue, component),
        };
        let polymer = (kind == MmcifMoleculeKind::Polymer).then(|| match poly_type {
            Some(value) => MmcifPolymerKind::from_entity_poly_type(value),
            None => MmcifPolymerKind::from_component(component),
        });
        (kind, polymer)
    }

    fn small_molecule_kind(
        &self,
        residue: &MmcifResidue,
        component: Option<&str>,
    ) -> MmcifMoleculeKind {
        let atoms = &self.structure.document().parsed.atoms;
        if component.is_some_and(|name| WATER_COMPONENTS.contains(&name)) {
            MmcifMoleculeKind::Water
        } else if residue
            .atom_indices
            .iter()
            .all(|&atom| is_metal(atoms[atom].element))
        {
            MmcifMoleculeKind::MetalIon
        } else {
            MmcifMoleculeKind::Ligand
        }
    }
}

/// Metals by the usual periodic-table split; B, Si, Ge, As, Sb and Te count
/// as nonmetals here.
pub(crate) fn is_metal(element: Element) -> bool {
    const NONMETALS: [u8; 23] = [
        1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 51, 52, 53, 54, 86,
    ];
    let number = element.atomic_number();
    number > 0 && number != 85 && !NONMETALS.contains(&number)
}
