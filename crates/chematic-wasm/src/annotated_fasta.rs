//! FASTA and one-letter sequences for `AnnotatedMolHandle`
//! (`chematic_mol::fasta`). `flavor` uses RDKit's `MolFromSequence`
//! numbering: 0 L-protein, 1 D-protein for lower case, 2-5 RNA, 6-9 DNA.

use chematic_mol::fasta;
use serde_json::json;
use wasm_bindgen::prelude::*;

use crate::annotated::AnnotatedMolHandle;

fn flavor(value: u32) -> Result<fasta::SequenceFlavor, String> {
    fasta::SequenceFlavor::from_rdkit_flavor(value)
        .ok_or_else(|| format!("unknown sequence flavor {value} (0-9)"))
}

fn handle(doc: chematic_core::annotated::AnnotatedMolecule) -> AnnotatedMolHandle {
    AnnotatedMolHandle { doc, outcome: None }
}

impl AnnotatedMolHandle {
    pub(crate) fn try_from_sequence(sequence: &str, flavor: u32) -> Result<Self, String> {
        fasta::sequence_to_molecule(sequence, self::flavor(flavor)?)
            .map(handle)
            .map_err(|e| e.to_string())
    }
    pub(crate) fn try_from_fasta(text: &str, flavor: u32) -> Result<Vec<Self>, String> {
        fasta::read_annotated_fasta(text, self::flavor(flavor)?, 0)
            .map(|docs| docs.into_iter().map(handle).collect())
            .map_err(|e| e.to_string())
    }
    pub(crate) fn try_to_fasta_json(&self) -> Result<String, String> {
        let written = fasta::write_annotated_fasta(std::slice::from_ref(&self.doc))
            .map_err(|e| e.to_string())?;
        let omitted: Vec<String> = written.omitted.iter().map(ToString::to_string).collect();
        Ok(json!({ "text": written.text, "omitted": omitted }).to_string())
    }
}

#[wasm_bindgen]
impl AnnotatedMolHandle {
    /// Build the all-atom molecule for a one-letter sequence (RDKit
    /// `MolFromSequence` flavors 0-9); atoms carry `pdb:*` properties.
    pub fn from_sequence(sequence: &str, flavor: u32) -> Result<AnnotatedMolHandle, JsValue> {
        Self::try_from_sequence(sequence, flavor).map_err(|e| JsValue::from_str(&e))
    }
    /// Read every FASTA record; the header text becomes `_Name`.
    pub fn from_fasta(text: &str, flavor: u32) -> Result<Vec<AnnotatedMolHandle>, JsValue> {
        Self::try_from_fasta(text, flavor).map_err(|e| JsValue::from_str(&e))
    }
    /// One-letter sequence from the residue labels (RDKit `MolToSequence`).
    pub fn to_sequence(&self) -> String {
        fasta::molecule_to_sequence(&self.doc)
    }
    /// Write one FASTA record: JSON `{"text", "omitted"}`.
    pub fn to_fasta_json(&self) -> Result<String, JsValue> {
        self.try_to_fasta_json().map_err(|e| JsValue::from_str(&e))
    }
}

#[cfg(test)]
mod tests {
    use super::AnnotatedMolHandle;

    #[test]
    fn fasta_round_trip() {
        let docs = AnnotatedMolHandle::try_from_fasta(">p\nAC\n>q\nag\n", 1).unwrap();
        assert_eq!(docs.len(), 2);
        assert_eq!(docs[1].to_sequence(), "ag".replace('g', "G"));
        let out: serde_json::Value =
            serde_json::from_str(&docs[0].try_to_fasta_json().unwrap()).unwrap();
        assert_eq!(out["text"], ">p\nAC\n");
        assert!(AnnotatedMolHandle::try_from_sequence("AX", 0).is_err());
        assert!(AnnotatedMolHandle::try_from_sequence("A", 10).is_err());
    }
}
