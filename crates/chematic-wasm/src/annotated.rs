//! `AnnotatedMolHandle`: the metadata-preserving edit API
//! (`chematic_core::annotated::AnnotatedMolecule`) for JavaScript.
//!
//! Renumbering, deletion, extraction, insertion and atom replacement keep
//! molecule/atom/bond properties, conformers, S-groups and source indices.
//! Every edit returns a new handle; the receiver is never changed, and the
//! old-to-new index maps of the edit are available from `last_edit_json()`.

use chematic_core::annotated::{AnnotatedMolecule, Conformer, EditError, EditOutcome, SGroup};
use chematic_core::{AtomIdx, BondIdx};
use serde_json::{Value, json};
use wasm_bindgen::prelude::*;

use crate::MolHandle;

/// A molecule with properties, conformers, S-groups and source indices that
/// survive every graph edit (including identity renumbering, where RDKit
/// drops molecule properties and S-groups).
#[wasm_bindgen]
pub struct AnnotatedMolHandle {
    pub(crate) doc: AnnotatedMolecule,
    pub(crate) outcome: Option<EditOutcome>,
}

fn edit_err(e: EditError) -> String {
    e.to_string()
}

fn index_err(kind: &str, idx: u32) -> String {
    format!("{kind} index {idx} is out of range")
}

fn js(e: String) -> JsValue {
    JsValue::from_str(&e)
}

fn props_json(props: &[(String, String)]) -> String {
    Value::Array(props.iter().map(|(k, v)| json!([k, v])).collect()).to_string()
}

fn opt_index<T: Copy>(v: &[Option<T>], f: impl Fn(T) -> u32) -> Value {
    Value::Array(
        v.iter()
            .map(|x| x.map_or(Value::Null, |x| json!(f(x))))
            .collect(),
    )
}

impl AnnotatedMolHandle {
    fn edited(result: Result<(AnnotatedMolecule, EditOutcome), EditError>) -> Result<Self, String> {
        let (doc, outcome) = result.map_err(edit_err)?;
        Ok(Self {
            doc,
            outcome: Some(outcome),
        })
    }

    fn atom(&self, idx: u32) -> Result<AtomIdx, String> {
        if (idx as usize) < self.doc.molecule().atom_count() {
            Ok(AtomIdx(idx))
        } else {
            Err(index_err("atom", idx))
        }
    }

    fn bond(&self, idx: u32) -> Result<BondIdx, String> {
        if (idx as usize) < self.doc.molecule().bond_count() {
            Ok(BondIdx(idx))
        } else {
            Err(index_err("bond", idx))
        }
    }
}

fn parse_sgroup(text: &str) -> Result<SGroup, String> {
    let v: Value = serde_json::from_str(text).map_err(|e| e.to_string())?;
    let indices = |key: &str| -> Result<Vec<u32>, String> {
        match v.get(key) {
            None | Some(Value::Null) => Ok(Vec::new()),
            Some(Value::Array(items)) => items
                .iter()
                .map(|x| {
                    x.as_u64()
                        .and_then(|n| u32::try_from(n).ok())
                        .ok_or_else(|| format!("{key} must hold nonnegative integers"))
                })
                .collect(),
            Some(_) => Err(format!("{key} must be an array")),
        }
    };
    let kind = v
        .get("kind")
        .and_then(Value::as_str)
        .ok_or("S-group needs a string kind")?
        .to_string();
    let parent = match v.get("parent") {
        None | Some(Value::Null) => None,
        Some(p) => Some(p.as_u64().ok_or("parent must be an integer or null")? as usize),
    };
    let fields = match v.get("fields") {
        None | Some(Value::Null) => Vec::new(),
        Some(Value::Array(items)) => items
            .iter()
            .map(|pair| match pair.as_array().map(Vec::as_slice) {
                Some([Value::String(k), Value::String(val)]) => Ok((k.clone(), val.clone())),
                _ => Err("fields must be [key, value] string pairs".to_string()),
            })
            .collect::<Result<_, _>>()?,
        Some(_) => return Err("fields must be an array".into()),
    };
    Ok(SGroup {
        kind,
        atoms: indices("atoms")?.into_iter().map(AtomIdx).collect(),
        bonds: indices("bonds")?.into_iter().map(BondIdx).collect(),
        parent,
        fields,
    })
}

#[wasm_bindgen]
impl AnnotatedMolHandle {
    /// Wrap a molecule. Every atom and bond gets the source `[input, index]`.
    #[wasm_bindgen(constructor)]
    pub fn new(mol: &MolHandle, input: u32) -> AnnotatedMolHandle {
        Self {
            doc: AnnotatedMolecule::new((*mol.inner).clone(), input),
            outcome: None,
        }
    }

    /// The graph as an ordinary molecule handle.
    pub fn molecule(&self) -> MolHandle {
        MolHandle {
            inner: std::rc::Rc::new(self.doc.molecule().clone()),
        }
    }

    pub fn atom_count(&self) -> usize {
        self.doc.molecule().atom_count()
    }

    pub fn bond_count(&self) -> usize {
        self.doc.molecule().bond_count()
    }

    /// Molecule properties as `[[key, value], ...]` in insertion order.
    pub fn properties_json(&self) -> String {
        props_json(self.doc.properties())
    }

    pub fn property(&self, key: &str) -> Option<String> {
        self.doc.property(key).map(str::to_string)
    }

    pub fn set_property(&mut self, key: &str, value: &str) {
        self.doc.set_property(key, value);
    }

    fn try_atom_properties_json(&self, idx: u32) -> Result<String, String> {
        Ok(props_json(self.doc.atom_properties(self.atom(idx)?)))
    }

    fn try_set_atom_property(&mut self, idx: u32, key: &str, value: &str) -> Result<(), String> {
        let idx = self.atom(idx)?;
        self.doc.set_atom_property(idx, key, value);
        Ok(())
    }

    fn try_bond_properties_json(&self, idx: u32) -> Result<String, String> {
        Ok(props_json(self.doc.bond_properties(self.bond(idx)?)))
    }

    fn try_set_bond_property(&mut self, idx: u32, key: &str, value: &str) -> Result<(), String> {
        let idx = self.bond(idx)?;
        self.doc.set_bond_property(idx, key, value);
        Ok(())
    }

    fn try_add_conformer(&mut self, xyz: Vec<f64>, is_3d: bool) -> Result<usize, String> {
        let (triples, rest) = xyz.as_chunks::<3>();
        if !rest.is_empty() {
            return Err("coordinates must be flat x, y, z triples".into());
        }
        let points = triples.to_vec();
        self.doc
            .add_conformer(Conformer { is_3d, points })
            .map_err(edit_err)
    }

    /// Conformers as `[{"is_3d": bool, "points": [[x, y, z], ...]}, ...]`.
    pub fn conformers_json(&self) -> String {
        Value::Array(
            self.doc
                .conformers()
                .iter()
                .map(|c| json!({"is_3d": c.is_3d, "points": c.points}))
                .collect(),
        )
        .to_string()
    }

    fn try_add_sgroup_json(&mut self, sgroup: &str) -> Result<usize, String> {
        let sgroup = parse_sgroup(sgroup)?;
        self.doc.add_sgroup(sgroup).map_err(edit_err)
    }

    /// S-groups in the same shape `add_sgroup_json` accepts.
    pub fn sgroups_json(&self) -> String {
        Value::Array(
            self.doc
                .sgroups()
                .iter()
                .map(|g| {
                    json!({
                        "kind": g.kind,
                        "atoms": g.atoms.iter().map(|a| a.0).collect::<Vec<_>>(),
                        "bonds": g.bonds.iter().map(|b| b.0).collect::<Vec<_>>(),
                        "parent": g.parent,
                        "fields": g.fields.iter().map(|(k, v)| json!([k, v])).collect::<Vec<_>>(),
                    })
                })
                .collect(),
        )
        .to_string()
    }

    /// `{"atoms": [[input, index] | null, ...], "bonds": [...]}`.
    pub fn sources_json(&self) -> String {
        let m = self.doc.molecule();
        let atoms: Vec<Value> = (0..m.atom_count() as u32)
            .map(|i| {
                self.doc
                    .atom_source(AtomIdx(i))
                    .map_or(Value::Null, |s| json!([s.input, s.index]))
            })
            .collect();
        let bonds: Vec<Value> = (0..m.bond_count() as u32)
            .map(|i| {
                self.doc
                    .bond_source(BondIdx(i))
                    .map_or(Value::Null, |s| json!([s.input, s.index]))
            })
            .collect();
        json!({"atoms": atoms, "bonds": bonds}).to_string()
    }

    /// Index maps of the edit that produced this handle:
    /// `{"atom_map": [new | null, ...], "bond_map": [...], "dropped_sgroups": [...]}`,
    /// or `null` for a handle not produced by an edit.
    pub fn last_edit_json(&self) -> String {
        match &self.outcome {
            None => "null".into(),
            Some(o) => json!({
                "atom_map": opt_index(&o.map.atoms, |a| a.0),
                "bond_map": opt_index(&o.map.bonds, |b| b.0),
                "dropped_sgroups": o.dropped_sgroups,
            })
            .to_string(),
        }
    }

    fn try_renumber_atoms(&self, order: Vec<u32>) -> Result<AnnotatedMolHandle, String> {
        let order: Vec<AtomIdx> = order.into_iter().map(AtomIdx).collect();
        Self::edited(self.doc.renumber_atoms(&order))
    }

    fn try_remove_atoms(&self, atoms: Vec<u32>) -> Result<AnnotatedMolHandle, String> {
        let atoms: Vec<AtomIdx> = atoms.into_iter().map(AtomIdx).collect();
        Self::edited(self.doc.remove_atoms(&atoms))
    }

    fn try_remove_bonds(&self, bonds: Vec<u32>) -> Result<AnnotatedMolHandle, String> {
        let bonds: Vec<BondIdx> = bonds.into_iter().map(BondIdx).collect();
        Self::edited(self.doc.remove_bonds(&bonds))
    }

    fn try_extract_atoms(&self, atoms: Vec<u32>) -> Result<AnnotatedMolHandle, String> {
        let atoms: Vec<AtomIdx> = atoms.into_iter().map(AtomIdx).collect();
        Self::edited(self.doc.extract_atoms(&atoms))
    }

    fn try_insert_molecule(
        &self,
        other: &AnnotatedMolHandle,
    ) -> Result<AnnotatedMolHandle, String> {
        Self::edited(self.doc.insert_molecule(&other.doc))
    }

    fn try_replace_atom_element(
        &self,
        idx: u32,
        symbol: &str,
    ) -> Result<AnnotatedMolHandle, String> {
        let idx = self.atom(idx)?;
        let element = chematic_core::Element::from_symbol(symbol)
            .ok_or_else(|| format!("unknown element: {symbol}"))?;
        let mut atom = self.doc.molecule().atom(idx).clone();
        atom.element = element;
        let doc = self.doc.replace_atom(idx, atom).map_err(edit_err)?;
        Ok(Self { doc, outcome: None })
    }

    pub fn atom_properties_json(&self, idx: u32) -> Result<String, JsValue> {
        self.try_atom_properties_json(idx).map_err(js)
    }
    pub fn set_atom_property(&mut self, idx: u32, key: &str, value: &str) -> Result<(), JsValue> {
        self.try_set_atom_property(idx, key, value).map_err(js)
    }
    pub fn bond_properties_json(&self, idx: u32) -> Result<String, JsValue> {
        self.try_bond_properties_json(idx).map_err(js)
    }
    pub fn set_bond_property(&mut self, idx: u32, key: &str, value: &str) -> Result<(), JsValue> {
        self.try_set_bond_property(idx, key, value).map_err(js)
    }
    /// Add a conformer from flat `[x0, y0, z0, x1, ...]` coordinates.
    /// Returns its index.
    pub fn add_conformer(&mut self, xyz: Vec<f64>, is_3d: bool) -> Result<usize, JsValue> {
        self.try_add_conformer(xyz, is_3d).map_err(js)
    }
    /// Add an S-group from `{"kind", "atoms", "bonds", "parent", "fields"}`
    /// (`fields` is `[[key, value], ...]`; a parent must be an earlier
    /// S-group). Returns its index.
    pub fn add_sgroup_json(&mut self, sgroup: &str) -> Result<usize, JsValue> {
        self.try_add_sgroup_json(sgroup).map_err(js)
    }
    /// Reorder atoms with `order[new] = old`.
    pub fn renumber_atoms(&self, order: Vec<u32>) -> Result<AnnotatedMolHandle, JsValue> {
        self.try_renumber_atoms(order).map_err(js)
    }
    /// Remove atoms and the bonds touching them.
    pub fn remove_atoms(&self, atoms: Vec<u32>) -> Result<AnnotatedMolHandle, JsValue> {
        self.try_remove_atoms(atoms).map_err(js)
    }
    /// Remove bonds; atoms are untouched.
    pub fn remove_bonds(&self, bonds: Vec<u32>) -> Result<AnnotatedMolHandle, JsValue> {
        self.try_remove_bonds(bonds).map_err(js)
    }
    /// Induced sub-graph on `atoms`, in that order.
    pub fn extract_atoms(&self, atoms: Vec<u32>) -> Result<AnnotatedMolHandle, JsValue> {
        self.try_extract_atoms(atoms).map_err(js)
    }
    /// Append `other` as a disjoint fragment. `last_edit_json()` maps
    /// `other`'s indices.
    pub fn insert_molecule(
        &self,
        other: &AnnotatedMolHandle,
    ) -> Result<AnnotatedMolHandle, JsValue> {
        self.try_insert_molecule(other).map_err(js)
    }
    /// Change atom `idx`'s element, keeping its index and every annotation.
    pub fn replace_atom_element(
        &self,
        idx: u32,
        symbol: &str,
    ) -> Result<AnnotatedMolHandle, JsValue> {
        self.try_replace_atom_element(idx, symbol).map_err(js)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn handle(smiles: &str) -> AnnotatedMolHandle {
        let mol = MolHandle {
            inner: std::rc::Rc::new(chematic_smiles::parse(smiles).unwrap()),
        };
        AnnotatedMolHandle::new(&mol, 0)
    }

    #[test]
    fn identity_and_reverse_keep_every_annotation() {
        let mut doc = handle("CC(=O)O");
        doc.set_property("_Name", "acetic acid");
        doc.try_set_atom_property(2, "label", "carbonyl O").unwrap();
        doc.try_set_bond_property(1, "kind", "C=O").unwrap();
        doc.try_add_conformer((0..12).map(f64::from).collect(), false)
            .unwrap();
        doc.try_add_sgroup_json(r#"{"kind":"SUP","atoms":[1,2,3],"fields":[["label","COOH"]]}"#)
            .unwrap();

        let same = doc.try_renumber_atoms(vec![0, 1, 2, 3]).unwrap();
        assert_eq!(same.properties_json(), doc.properties_json());
        assert_eq!(same.sgroups_json(), doc.sgroups_json());
        assert_eq!(same.conformers_json(), doc.conformers_json());

        let moved = doc.try_renumber_atoms(vec![3, 2, 1, 0]).unwrap();
        let edit: Value = serde_json::from_str(&moved.last_edit_json()).unwrap();
        assert_eq!(edit["atom_map"], json!([3, 2, 1, 0]));
        assert_eq!(
            moved.try_atom_properties_json(1).unwrap(),
            r#"[["label","carbonyl O"]]"#
        );
        assert_eq!(
            moved.try_bond_properties_json(1).unwrap(),
            r#"[["kind","C=O"]]"#
        );
        let sgroups: Value = serde_json::from_str(&moved.sgroups_json()).unwrap();
        assert_eq!(sgroups[0]["atoms"], json!([2, 1, 0]));
        let conformers: Value = serde_json::from_str(&moved.conformers_json()).unwrap();
        assert_eq!(conformers[0]["points"][0], json!([9.0, 10.0, 11.0]));
        let sources: Value = serde_json::from_str(&moved.sources_json()).unwrap();
        assert_eq!(sources["atoms"][0], json!([0, 3]));
    }

    #[test]
    fn removal_insertion_and_refusals() {
        let mut doc = handle("CCO");
        doc.try_add_sgroup_json(r#"{"kind":"DAT","atoms":[2]}"#)
            .unwrap();
        let removed = doc.try_remove_atoms(vec![2]).unwrap();
        let edit: Value = serde_json::from_str(&removed.last_edit_json()).unwrap();
        assert_eq!(edit["dropped_sgroups"], json!([0]));
        assert_eq!(edit["atom_map"], json!([0, 1, null]));
        assert_eq!(removed.atom_count(), 2);

        let joined = doc.try_insert_molecule(&handle("N")).unwrap();
        assert_eq!(joined.atom_count(), 4);
        let edit: Value = serde_json::from_str(&joined.last_edit_json()).unwrap();
        assert_eq!(edit["atom_map"], json!([3]));

        let piece = doc.try_extract_atoms(vec![2, 1]).unwrap();
        let sources: Value = serde_json::from_str(&piece.sources_json()).unwrap();
        assert_eq!(sources["atoms"], json!([[0, 2], [0, 1]]));
        assert_eq!(doc.try_remove_bonds(vec![0]).unwrap().bond_count(), 1);
        let s = doc.try_replace_atom_element(2, "S").unwrap();
        assert_eq!(s.sgroups_json(), doc.sgroups_json());

        assert!(doc.try_add_conformer(vec![0.0; 4], true).is_err());
        assert!(
            doc.try_add_sgroup_json(r#"{"kind":"SUP","atoms":[9]}"#)
                .is_err()
        );
        assert!(doc.try_add_sgroup_json(r#"{"atoms":[0]}"#).is_err());
        assert!(
            doc.try_add_sgroup_json(r#"{"kind":"SUP","fields":[["a"]]}"#)
                .is_err()
        );
        assert!(doc.try_set_atom_property(9, "k", "v").is_err());
        assert!(doc.try_bond_properties_json(9).is_err());
        assert!(doc.try_replace_atom_element(0, "Xx").is_err());
        assert_eq!(doc.last_edit_json(), "null");
        assert_eq!(doc.property("missing"), None);
        assert_eq!(doc.molecule().atom_count(), 3);
    }
}
