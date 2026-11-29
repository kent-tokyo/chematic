//! File readers and writers for `AnnotatedMolHandle`
//! (`chematic_mol::annotated_io`). Writers return JSON
//! `{"text": ..., "omitted": [...]}` naming everything the format could not
//! hold.

use chematic_core::annotated::AnnotatedMolecule;
use chematic_mol::MolFormat;
use chematic_mol::annotated_io as io;
use serde_json::json;
use wasm_bindgen::prelude::*;

use crate::annotated::AnnotatedMolHandle;

fn handle(doc: AnnotatedMolecule) -> AnnotatedMolHandle {
    AnnotatedMolHandle { doc, outcome: None }
}

fn format(v3000: bool) -> MolFormat {
    if v3000 {
        MolFormat::V3000
    } else {
        MolFormat::V2000
    }
}

fn written_json(written: &io::AnnotatedWrite) -> String {
    let omitted: Vec<String> = written.omitted.iter().map(ToString::to_string).collect();
    json!({ "text": written.text, "omitted": omitted }).to_string()
}

impl AnnotatedMolHandle {
    pub(crate) fn try_from_molblock(text: &str, input: u32) -> Result<Self, String> {
        io::read_annotated_mol(text, input)
            .map(handle)
            .map_err(|e| e.to_string())
    }
    pub(crate) fn try_to_molblock_json(&self, v3000: bool) -> Result<String, String> {
        io::write_annotated_mol(&self.doc, format(v3000))
            .map(|w| written_json(&w))
            .map_err(|e| e.to_string())
    }
    pub(crate) fn try_from_sdf(text: &str) -> Result<Vec<Self>, String> {
        io::read_annotated_sdf(text)
            .map(|docs| docs.into_iter().map(handle).collect())
            .map_err(|e| e.to_string())
    }
    pub(crate) fn try_from_cdxml(text: &str) -> Result<Vec<Self>, String> {
        io::read_annotated_cdxml(text)
            .map(|docs| docs.into_iter().map(handle).collect())
            .map_err(|e| e.to_string())
    }
    pub(crate) fn index_fields_json(&self, sgroup: usize) -> String {
        let fields: Vec<_> = self
            .doc
            .sgroup_index_fields(sgroup)
            .iter()
            .map(|f| {
                json!({
                    "key": f.key,
                    "atoms": f.atoms.iter().map(|a| a.map(|a| a.0)).collect::<Vec<_>>(),
                    "bonds": f.bonds.iter().map(|b| b.map(|b| b.0)).collect::<Vec<_>>(),
                    "text": f.text,
                })
            })
            .collect();
        serde_json::Value::Array(fields).to_string()
    }
}

#[wasm_bindgen]
impl AnnotatedMolHandle {
    /// Read one MOL block (V2000 or V3000) with S-groups, coordinates and
    /// header.
    pub fn from_molblock(text: &str, input: u32) -> Result<AnnotatedMolHandle, JsValue> {
        Self::try_from_molblock(text, input).map_err(|e| JsValue::from_str(&e))
    }
    /// Write a MOL block: JSON `{"text", "omitted"}`.
    pub fn to_molblock_json(&self, v3000: bool) -> Result<String, JsValue> {
        self.try_to_molblock_json(v3000)
            .map_err(|e| JsValue::from_str(&e))
    }
    /// Read every SD record; data items become molecule properties.
    pub fn from_sdf(text: &str) -> Result<Vec<AnnotatedMolHandle>, JsValue> {
        Self::try_from_sdf(text).map_err(|e| JsValue::from_str(&e))
    }
    /// Read every CDXML molecule; abbreviations become `SUP` S-groups.
    pub fn from_cdxml(text: &str) -> Result<Vec<AnnotatedMolHandle>, JsValue> {
        Self::try_from_cdxml(text).map_err(|e| JsValue::from_str(&e))
    }
    /// Write a CDXML document: JSON `{"text", "omitted"}`.
    pub fn to_cdxml_json(&self) -> String {
        written_json(&io::write_annotated_cdxml(&self.doc))
    }
    /// Index-bearing fields of S-group `sgroup` as JSON
    /// `[{"key", "atoms", "bonds", "text"}]` (`null` for a removed atom).
    pub fn sgroup_index_fields_json(&self, sgroup: usize) -> String {
        self.index_fields_json(sgroup)
    }
}

#[cfg(test)]
mod tests {
    use super::AnnotatedMolHandle;

    const V2000: &str =
        include_str!("../../chematic-mol/tests/fixtures/annotated/sgroups_v2000.mol");

    #[test]
    fn molblock_round_trip_keeps_index_fields() {
        let doc = AnnotatedMolHandle::try_from_molblock(V2000, 0).unwrap();
        assert!(doc.index_fields_json(0).contains("\"SAP\""));
        for v3000 in [false, true] {
            let out: serde_json::Value =
                serde_json::from_str(&doc.try_to_molblock_json(v3000).unwrap()).unwrap();
            let text = out["text"].as_str().unwrap();
            let back = AnnotatedMolHandle::try_from_molblock(text, 0).unwrap();
            assert_eq!(back.index_fields_json(0), doc.index_fields_json(0));
        }
        let record = format!("{V2000}> <ID>\nX-1\n\n$$$$\n");
        assert_eq!(AnnotatedMolHandle::try_from_sdf(&record).unwrap().len(), 1);
        assert!(AnnotatedMolHandle::try_from_molblock("junk", 0).is_err());
        assert!(AnnotatedMolHandle::try_from_cdxml("<CDXML/>").is_ok());
    }
}
