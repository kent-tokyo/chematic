//! Solvent-accessible surface area of an mmCIF selection.
use super::mmcif_selection::{PyMmcifSelection, PyMmcifStructure};
use super::mmcif_structure::structure_error;
use super::*;

use chematic_mol::{MmcifSasa, MmcifSasaOptions, MmcifSasaRadiusSource};

fn sasa_dict<'py>(py: Python<'py>, sasa: &MmcifSasa) -> PyResult<Bound<'py, PyDict>> {
    let out = PyDict::new(py);
    out.set_item("total", sasa.total)?;
    out.set_item("polar", sasa.polar)?;
    out.set_item("apolar", sasa.apolar)?;
    out.set_item("unclassified", sasa.unclassified)?;
    let mut atoms = Vec::with_capacity(sasa.atoms.len());
    for atom in &sasa.atoms {
        let d = PyDict::new(py);
        d.set_item("atom_index", atom.atom_index)?;
        d.set_item("radius", atom.radius)?;
        d.set_item(
            "radius_source",
            match atom.radius_source {
                MmcifSasaRadiusSource::ProtOr => "protor",
                _ => "element",
            },
        )?;
        d.set_item("polar", atom.polar)?;
        d.set_item("area", atom.area)?;
        atoms.push(d);
    }
    out.set_item("atoms", atoms)?;
    let mut residues = Vec::with_capacity(sasa.residues.len());
    for residue in &sasa.residues {
        let d = PyDict::new(py);
        d.set_item("residue_index", residue.residue_index)?;
        d.set_item("total", residue.total)?;
        d.set_item("polar", residue.polar)?;
        d.set_item("apolar", residue.apolar)?;
        d.set_item("unclassified", residue.unclassified)?;
        residues.push(d);
    }
    out.set_item("residues", residues)?;
    out.set_item("skipped_hydrogens", sasa.skipped_hydrogens.clone())?;
    Ok(out)
}

#[pymethods]
impl PyMmcifStructure {
    /// Shrake-Rupley solvent-accessible surface area (Å²) of ``selection``,
    /// measured as if the selected atoms were alone.
    ///
    /// The selection must lie in one model with at most one alternate
    /// location per residue. Radii are ProtOr radii (FreeSASA's default
    /// classifier) for standard amino-acid and nucleotide atoms and water,
    /// element radii otherwise; an element without a radius (metals) raises
    /// ``ValueError``. Hydrogens are left out unless ``include_hydrogens``.
    ///
    /// Returns ``total``, ``polar``, ``apolar``, ``unclassified``, ``atoms``
    /// (``atom_index``, ``radius``, ``radius_source`` ``"protor"`` or
    /// ``"element"``, ``polar`` True/False/None, ``area``), ``residues``
    /// (``residue_index``, ``total``, ``polar``, ``apolar``,
    /// ``unclassified``) and ``skipped_hydrogens``.
    #[pyo3(signature = (selection, *, probe_radius=1.4, sphere_points=100, include_hydrogens=false))]
    fn sasa<'py>(
        &self,
        py: Python<'py>,
        selection: &PyMmcifSelection,
        probe_radius: f64,
        sphere_points: usize,
        include_hydrogens: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let query = self.own(selection)?;
        let options = MmcifSasaOptions::new()
            .probe_radius(probe_radius)
            .sphere_points(sphere_points)
            .include_hydrogens(include_hydrogens);
        let structure = &self.inner;
        let sasa = py
            .detach(|| structure.sasa(query, &options))
            .map_err(structure_error)?;
        sasa_dict(py, &sasa)
    }
}
