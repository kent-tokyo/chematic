//! FASTA and one-letter sequences for `AnnotatedMol`
//! (`chematic_mol::fasta`). `flavor` uses RDKit's `MolFromSequence`
//! numbering: 0 L-protein, 1 D-protein for lower case, 2-5 RNA, 6-9 DNA.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use chematic_mol::fasta;

use crate::annotated::AnnotatedMol;

fn flavor(value: u32) -> PyResult<fasta::SequenceFlavor> {
    fasta::SequenceFlavor::from_rdkit_flavor(value)
        .ok_or_else(|| PyValueError::new_err(format!("unknown sequence flavor {value} (0-9)")))
}

fn fasta_err(e: fasta::FastaError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

#[pymethods]
impl AnnotatedMol {
    /// Build the all-atom molecule for a one-letter sequence (RDKit
    /// `MolFromSequence`); atoms carry `pdb:*` residue properties.
    #[staticmethod]
    #[pyo3(signature = (sequence, flavor = 0))]
    fn from_sequence(sequence: &str, flavor: u32) -> PyResult<AnnotatedMol> {
        fasta::sequence_to_molecule(sequence, self::flavor(flavor)?)
            .map(|doc| AnnotatedMol { doc })
            .map_err(fasta_err)
    }

    /// Read every FASTA record; the header text becomes `_Name`.
    #[staticmethod]
    #[pyo3(signature = (text, flavor = 0, input = 0))]
    fn from_fasta(text: &str, flavor: u32, input: u32) -> PyResult<Vec<AnnotatedMol>> {
        fasta::read_annotated_fasta(text, self::flavor(flavor)?, input)
            .map(|docs| docs.into_iter().map(|doc| AnnotatedMol { doc }).collect())
            .map_err(fasta_err)
    }

    /// One-letter sequence from the residue labels (RDKit `MolToSequence`);
    /// empty when no atom has a residue name.
    fn to_sequence(&self) -> String {
        fasta::molecule_to_sequence(&self.doc)
    }

    /// Write `docs` as FASTA records. Returns `(text, omitted)`.
    #[staticmethod]
    fn to_fasta(docs: Vec<PyRef<'_, AnnotatedMol>>) -> PyResult<(String, Vec<String>)> {
        let docs: Vec<_> = docs.iter().map(|d| d.doc.clone()).collect();
        let written = fasta::write_annotated_fasta(&docs).map_err(fasta_err)?;
        Ok((
            written.text,
            written.omitted.iter().map(ToString::to_string).collect(),
        ))
    }
}
