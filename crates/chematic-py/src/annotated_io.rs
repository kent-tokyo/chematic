//! File readers and writers for `AnnotatedMol`
//! (`chematic_mol::annotated_io`): load MOL/SDF/CDXML with S-groups,
//! coordinates, properties and source indices, edit, and save again.
//! Writers return the text plus a list of what the format could not hold.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use chematic_mol::MolFormat;
use chematic_mol::annotated_io as io;

use crate::annotated::AnnotatedMol;

type IndexField = (String, Vec<Option<u32>>, Vec<Option<u32>>, String);

fn io_err(e: io::AnnotatedIoError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn format(v3000: bool) -> MolFormat {
    if v3000 {
        MolFormat::V3000
    } else {
        MolFormat::V2000
    }
}

fn texts(omitted: &[io::Omission]) -> Vec<String> {
    omitted.iter().map(ToString::to_string).collect()
}

fn wrap(docs: Vec<chematic_core::annotated::AnnotatedMolecule>) -> Vec<AnnotatedMol> {
    docs.into_iter().map(|doc| AnnotatedMol { doc }).collect()
}

#[pymethods]
impl AnnotatedMol {
    /// Read one MOL block (V2000 or V3000) with its S-groups, coordinates
    /// and header; atoms and bonds get the source `(input, file position)`.
    #[staticmethod]
    #[pyo3(signature = (text, input = 0))]
    fn from_molblock(text: &str, input: u32) -> PyResult<AnnotatedMol> {
        io::read_annotated_mol(text, input)
            .map(|doc| AnnotatedMol { doc })
            .map_err(io_err)
    }

    /// Read a linear BigSMILES polymer (repeat units with two bonding
    /// descriptors each, end groups outside the braces). A homopolymer gets
    /// one `SRU` S-group; a copolymer gets a `COP` (`SUBTYPE=RAN`) with one
    /// child `SRU` per unit, each written once in the given order. Missing
    /// end groups become `*` atoms. Raises `ValueError` for syntax errors
    /// and for BigSMILES outside that subset (end groups inside the braces,
    /// several stochastic objects, junction stereo).
    #[staticmethod]
    fn from_bigsmiles(text: &str) -> PyResult<AnnotatedMol> {
        chematic_mol::read_bigsmiles(text)
            .map(|doc| AnnotatedMol { doc })
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Write a molecule with one `SRU` S-group, or one `COP` (random or
    /// unspecified) with child `SRU`s, as BigSMILES (`[$]` descriptors for
    /// `CONNECT=EU`, otherwise `[<]`/`[>]`).
    fn to_bigsmiles(&self) -> PyResult<String> {
        chematic_mol::write_bigsmiles(&self.doc).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Write a MOL block. Returns `(text, omitted)`, where `omitted` names
    /// everything the file could not hold (empty when nothing was lost).
    #[pyo3(signature = (v3000 = false))]
    fn to_molblock(&self, v3000: bool) -> PyResult<(String, Vec<String>)> {
        let written = io::write_annotated_mol(&self.doc, format(v3000)).map_err(io_err)?;
        Ok((written.text, texts(&written.omitted)))
    }

    /// Read every SD record; data items become molecule properties.
    #[staticmethod]
    fn from_sdf(text: &str) -> PyResult<Vec<AnnotatedMol>> {
        io::read_annotated_sdf(text).map(wrap).map_err(io_err)
    }

    /// Write `docs` as an SD file. Returns `(text, [(record, omitted)])`.
    #[staticmethod]
    #[pyo3(signature = (docs, v3000 = false))]
    fn to_sdf(
        docs: Vec<PyRef<'_, AnnotatedMol>>,
        v3000: bool,
    ) -> PyResult<(String, Vec<(usize, String)>)> {
        let docs: Vec<_> = docs.iter().map(|d| d.doc.clone()).collect();
        let written = io::write_annotated_sdf(&docs, format(v3000)).map_err(io_err)?;
        let omitted = written
            .omitted
            .iter()
            .map(|(i, o)| (*i, o.to_string()))
            .collect();
        Ok((written.text, omitted))
    }

    /// Read every molecule of a CDXML document; abbreviations become `SUP`
    /// S-groups.
    #[staticmethod]
    fn from_cdxml(text: &str) -> PyResult<Vec<AnnotatedMol>> {
        io::read_annotated_cdxml(text).map(wrap).map_err(io_err)
    }

    /// Write a CDXML document. Returns `(text, omitted)`.
    fn to_cdxml(&self) -> (String, Vec<String>) {
        let written = io::write_annotated_cdxml(&self.doc);
        (written.text, texts(&written.omitted))
    }

    /// Index-bearing fields of S-group `sgroup` (`SAP`, `PATOMS`, `CSTATE`,
    /// ...) as `(key, atoms, bonds, text)`; an atom or bond removed by an
    /// edit is `None`.
    fn sgroup_index_fields(&self, sgroup: usize) -> Vec<IndexField> {
        self.doc
            .sgroup_index_fields(sgroup)
            .iter()
            .map(|f| {
                (
                    f.key.clone(),
                    f.atoms.iter().map(|a| a.map(|a| a.0)).collect(),
                    f.bonds.iter().map(|b| b.map(|b| b.0)).collect(),
                    f.text.clone(),
                )
            })
            .collect()
    }
}
