//! `AnnotatedMol`: the metadata-preserving edit API
//! (`chematic_core::annotated::AnnotatedMolecule`) for Python.
//!
//! Edits return a new `AnnotatedMol` plus an outcome dict; the receiver is
//! never changed. Molecule/atom/bond properties, conformers, S-groups and
//! source indices survive renumbering, deletion, extraction, insertion and
//! atom replacement, including identity renumbering (where RDKit drops
//! molecule properties and S-groups).

use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use chematic_core::annotated::{AnnotatedMolecule, Conformer, EditError, EditOutcome, SGroup};
use chematic_core::{AtomIdx, BondIdx, Element};

use crate::{Mol, PropertyStore};

type Pair = (String, String);
type SgroupTuple = (String, Vec<u32>, Vec<u32>, Option<usize>, Vec<Pair>);

/// A molecule with properties, conformers, S-groups and source indices kept
/// consistent across graph edits.
#[pyclass(name = "AnnotatedMol", skip_from_py_object)]
#[derive(Clone)]
pub struct AnnotatedMol {
    pub(crate) doc: AnnotatedMolecule,
}

fn edit_err(e: EditError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn outcome_dict<'py>(py: Python<'py>, o: &EditOutcome) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    let atoms: Vec<Option<u32>> = o.map.atoms.iter().map(|a| a.map(|a| a.0)).collect();
    let bonds: Vec<Option<u32>> = o.map.bonds.iter().map(|b| b.map(|b| b.0)).collect();
    d.set_item("atom_map", atoms)?;
    d.set_item("bond_map", bonds)?;
    d.set_item("dropped_sgroups", o.dropped_sgroups.clone())?;
    Ok(d)
}

/// Register the editable-molecule classes (`RWMol`, `AnnotatedMol`).
pub(crate) fn register_editing_classes(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<crate::rwmol::RWMol>()?;
    m.add_class::<AnnotatedMol>()
}

fn atoms(v: Vec<u32>) -> Vec<AtomIdx> {
    v.into_iter().map(AtomIdx).collect()
}

impl AnnotatedMol {
    fn atom(&self, idx: u32) -> PyResult<AtomIdx> {
        if (idx as usize) < self.doc.molecule().atom_count() {
            Ok(AtomIdx(idx))
        } else {
            Err(PyIndexError::new_err(format!(
                "atom index {idx} is out of range"
            )))
        }
    }

    fn bond(&self, idx: u32) -> PyResult<BondIdx> {
        if (idx as usize) < self.doc.molecule().bond_count() {
            Ok(BondIdx(idx))
        } else {
            Err(PyIndexError::new_err(format!(
                "bond index {idx} is out of range"
            )))
        }
    }

    fn finish<'py>(
        py: Python<'py>,
        result: Result<(AnnotatedMolecule, EditOutcome), EditError>,
    ) -> PyResult<(AnnotatedMol, Bound<'py, PyDict>)> {
        let (doc, outcome) = result.map_err(edit_err)?;
        Ok((AnnotatedMol { doc }, outcome_dict(py, &outcome)?))
    }
}

#[pymethods]
impl AnnotatedMol {
    /// Wrap `mol`. Its properties become molecule properties (sorted by key);
    /// every atom and bond gets the source `(input, index)`.
    #[new]
    #[pyo3(signature = (mol, input = 0))]
    fn new(mol: &Mol, input: u32) -> Self {
        let mut doc = AnnotatedMolecule::new((*mol.inner).clone(), input);
        let mut props: Vec<(&String, &String)> = mol.props.iter().collect();
        props.sort();
        for (k, v) in props {
            doc.set_property(k.clone(), v.clone());
        }
        AnnotatedMol { doc }
    }

    /// The graph as a `Mol` carrying the molecule properties as strings.
    #[getter]
    fn mol(&self) -> Mol {
        let mut out = Mol::bare(self.doc.molecule().clone());
        out.props = self
            .doc
            .properties()
            .iter()
            .cloned()
            .collect::<PropertyStore>();
        out
    }

    #[getter]
    fn atom_count(&self) -> usize {
        self.doc.molecule().atom_count()
    }

    #[getter]
    fn bond_count(&self) -> usize {
        self.doc.molecule().bond_count()
    }

    /// Molecule properties as `(key, value)` pairs in insertion order.
    #[getter]
    fn properties(&self) -> Vec<Pair> {
        self.doc.properties().clone()
    }

    fn get_property(&self, key: &str) -> Option<String> {
        self.doc.property(key).map(str::to_string)
    }

    fn set_property(&mut self, key: String, value: String) {
        self.doc.set_property(key, value);
    }

    fn atom_properties(&self, idx: u32) -> PyResult<Vec<Pair>> {
        Ok(self.doc.atom_properties(self.atom(idx)?).clone())
    }

    fn set_atom_property(&mut self, idx: u32, key: String, value: String) -> PyResult<()> {
        let idx = self.atom(idx)?;
        self.doc.set_atom_property(idx, key, value);
        Ok(())
    }

    fn bond_properties(&self, idx: u32) -> PyResult<Vec<Pair>> {
        Ok(self.doc.bond_properties(self.bond(idx)?).clone())
    }

    fn set_bond_property(&mut self, idx: u32, key: String, value: String) -> PyResult<()> {
        let idx = self.bond(idx)?;
        self.doc.set_bond_property(idx, key, value);
        Ok(())
    }

    /// Add a conformer with one `(x, y, z)` per atom; returns its index.
    #[pyo3(signature = (points, is_3d = true))]
    fn add_conformer(&mut self, points: Vec<[f64; 3]>, is_3d: bool) -> PyResult<usize> {
        self.doc
            .add_conformer(Conformer { is_3d, points })
            .map_err(edit_err)
    }

    /// Conformers as `(is_3d, [(x, y, z), ...])`.
    #[getter]
    fn conformers(&self) -> Vec<(bool, Vec<[f64; 3]>)> {
        self.doc
            .conformers()
            .iter()
            .map(|c| (c.is_3d, c.points.clone()))
            .collect()
    }

    /// Add an S-group; `parent` must be an earlier S-group. Returns its index.
    #[pyo3(signature = (kind, atoms, bonds = Vec::new(), parent = None, fields = Vec::new()))]
    fn add_sgroup(
        &mut self,
        kind: String,
        atoms: Vec<u32>,
        bonds: Vec<u32>,
        parent: Option<usize>,
        fields: Vec<Pair>,
    ) -> PyResult<usize> {
        self.doc
            .add_sgroup(SGroup {
                kind,
                atoms: atoms.into_iter().map(AtomIdx).collect(),
                bonds: bonds.into_iter().map(BondIdx).collect(),
                parent,
                fields,
            })
            .map_err(edit_err)
    }

    /// S-groups as `(kind, atoms, bonds, parent, fields)`.
    #[getter]
    fn sgroups(&self) -> Vec<SgroupTuple> {
        self.doc
            .sgroups()
            .iter()
            .map(|g| {
                (
                    g.kind.clone(),
                    g.atoms.iter().map(|a| a.0).collect(),
                    g.bonds.iter().map(|b| b.0).collect(),
                    g.parent,
                    g.fields.clone(),
                )
            })
            .collect()
    }

    /// `(input, index)` of the original atom, or `None`.
    fn atom_source(&self, idx: u32) -> PyResult<Option<(u32, u32)>> {
        Ok(self
            .doc
            .atom_source(self.atom(idx)?)
            .map(|s| (s.input, s.index)))
    }

    /// `(input, index)` of the original bond, or `None`.
    fn bond_source(&self, idx: u32) -> PyResult<Option<(u32, u32)>> {
        Ok(self
            .doc
            .bond_source(self.bond(idx)?)
            .map(|s| (s.input, s.index)))
    }

    /// Reorder atoms with `order[new] = old`.
    fn renumber_atoms<'py>(
        &self,
        py: Python<'py>,
        order: Vec<u32>,
    ) -> PyResult<(AnnotatedMol, Bound<'py, PyDict>)> {
        Self::finish(py, self.doc.renumber_atoms(&atoms(order)))
    }

    /// Remove atoms and the bonds touching them.
    fn remove_atoms<'py>(
        &self,
        py: Python<'py>,
        atoms_to_remove: Vec<u32>,
    ) -> PyResult<(AnnotatedMol, Bound<'py, PyDict>)> {
        Self::finish(py, self.doc.remove_atoms(&atoms(atoms_to_remove)))
    }

    /// Remove bonds; atoms are untouched.
    fn remove_bonds<'py>(
        &self,
        py: Python<'py>,
        bonds: Vec<u32>,
    ) -> PyResult<(AnnotatedMol, Bound<'py, PyDict>)> {
        let bonds: Vec<BondIdx> = bonds.into_iter().map(BondIdx).collect();
        Self::finish(py, self.doc.remove_bonds(&bonds))
    }

    /// Induced sub-graph on `atoms`, in that order.
    fn extract_atoms<'py>(
        &self,
        py: Python<'py>,
        atoms_to_keep: Vec<u32>,
    ) -> PyResult<(AnnotatedMol, Bound<'py, PyDict>)> {
        Self::finish(py, self.doc.extract_atoms(&atoms(atoms_to_keep)))
    }

    /// Append `other` as a disjoint fragment; the maps are for `other`.
    fn insert_molecule<'py>(
        &self,
        py: Python<'py>,
        other: &AnnotatedMol,
    ) -> PyResult<(AnnotatedMol, Bound<'py, PyDict>)> {
        Self::finish(py, self.doc.insert_molecule(&other.doc))
    }

    /// Change atom `idx`'s element, keeping its index and every annotation.
    fn replace_atom_element(&self, idx: u32, symbol: &str) -> PyResult<AnnotatedMol> {
        let idx = self.atom(idx)?;
        let element = Element::from_symbol(symbol)
            .ok_or_else(|| PyValueError::new_err(format!("unknown element: {symbol}")))?;
        let mut atom = self.doc.molecule().atom(idx).clone();
        atom.element = element;
        let doc = self.doc.replace_atom(idx, atom).map_err(edit_err)?;
        Ok(AnnotatedMol { doc })
    }

    fn __repr__(&self) -> String {
        format!(
            "AnnotatedMol(atoms={}, bonds={}, properties={}, conformers={}, sgroups={})",
            self.doc.molecule().atom_count(),
            self.doc.molecule().bond_count(),
            self.doc.properties().len(),
            self.doc.conformers().len(),
            self.doc.sgroups().len()
        )
    }
}
