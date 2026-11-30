//! FASTA sequence files and one-letter residue sequences as molecules.
//!
//! Open Babel reads and writes FASTA (`fa`, `fasta`, `fsa`), and RDKit offers
//! `MolFromSequence`, `MolFromFASTA`, `MolToSequence` and `MolToFASTA`. This
//! module provides both directions on [`AnnotatedMolecule`]:
//!
//! * [`sequence_to_molecule`] builds the all-atom molecule (heavy atoms,
//!   implicit hydrogens, stereo) for a one-letter peptide, RNA or DNA sequence.
//!   The graph, atom order and residue labels match RDKit 2026.09's
//!   `MolFromSequence` for every [`SequenceFlavor`] (checked against RDKit in
//!   `validation/fasta-sequence-rdkit-2026-11-30.md`).
//! * [`read_annotated_fasta`] reads every record of a FASTA file. RDKit's
//!   `MolFromFASTA` reads only one record, and crashes on a second `>` header;
//!   whitespace inside a sequence line makes RDKit return a broken molecule.
//!   Here whitespace is ignored and each record becomes its own molecule.
//! * [`molecule_to_sequence`] and [`write_annotated_fasta`] go back from
//!   residue labels to one-letter text, like RDKit's `MolToSequence` /
//!   `MolToFASTA`.
//!
//! # What is carried
//!
//! | FASTA data | In the document |
//! |---|---|
//! | Header text after `>` | molecule property `_Name` |
//! | Each residue letter | atoms with properties [`ATOM_NAME_PROPERTY`], [`RESIDUE_NAME_PROPERTY`], [`RESIDUE_NUMBER_PROPERTY`], [`CHAIN_ID_PROPERTY`] |
//! | Residue position | atom [`SourceRef`] `(input, residue ordinal)` |
//!
//! FASTA holds no coordinates, charges or arbitrary chemistry: the writer
//! lists every other annotation in [`AnnotatedWrite::omitted`].
//!
//! Unknown letters (`X`, `B`, `Z`, `J`, `O`, `U` in a protein, anything but
//! `ACGTU` in a nucleic acid) are refused with a typed error instead of being
//! skipped. A single trailing `*` (translation stop) is accepted.

use chematic_core::annotated::{AnnotatedMolecule, SourceRef};
use chematic_core::{AtomIdx, BondIdx};

use crate::annotated_io::{AnnotatedWrite, NAME_PROPERTY, Omission};

#[path = "fasta/build.rs"]
mod build;
#[path = "fasta/templates.rs"]
mod templates;
#[cfg(test)]
#[path = "fasta/tests.rs"]
mod tests;

/// Atom property: PDB atom name, e.g. `CA`, `O5'`.
pub const ATOM_NAME_PROPERTY: &str = "pdb:atom_name";
/// Atom property: PDB residue name, e.g. `ALA`, `DAL`, `A`, `DA`, `2PO`.
pub const RESIDUE_NAME_PROPERTY: &str = "pdb:residue_name";
/// Atom property: 1-based residue number.
pub const RESIDUE_NUMBER_PROPERTY: &str = "pdb:residue_number";
/// Atom property: chain identifier (`A` for built sequences).
pub const CHAIN_ID_PROPERTY: &str = "pdb:chain_id";

/// Which residues a sequence's letters stand for.
///
/// [`SequenceFlavor::from_rdkit_flavor`] maps RDKit's integer `flavor`
/// argument (0–9) onto these variants.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SequenceFlavor {
    /// L-amino acids; lower-case letters are also L (RDKit flavor 0).
    #[default]
    Protein,
    /// Upper-case letters are L-, lower-case letters D-amino acids (RDKit
    /// flavor 1).
    ProteinLowercaseD,
    /// Ribonucleotides `A C G U T` with optional terminal phosphates
    /// (RDKit flavors 2–5).
    Rna { cap_5: bool, cap_3: bool },
    /// Deoxyribonucleotides `A C G T U` with optional terminal phosphates
    /// (RDKit flavors 6–9).
    Dna { cap_5: bool, cap_3: bool },
}

impl SequenceFlavor {
    /// RDKit `MolFromSequence(seq, flavor)` numbering: 0 L-protein,
    /// 1 D-protein for lower case, 2–5 RNA (no cap, 5′, 3′, both), 6–9 DNA
    /// (same caps). Returns `None` for any other number.
    pub fn from_rdkit_flavor(flavor: u32) -> Option<Self> {
        let caps = |n: u32| (n & 1 == 1, n & 2 == 2);
        Some(match flavor {
            0 => Self::Protein,
            1 => Self::ProteinLowercaseD,
            2..=5 => {
                let (cap_5, cap_3) = caps(flavor - 2);
                Self::Rna { cap_5, cap_3 }
            }
            6..=9 => {
                let (cap_5, cap_3) = caps(flavor - 6);
                Self::Dna { cap_5, cap_3 }
            }
            _ => return None,
        })
    }
}

/// Size limits for sequence building and FASTA reading.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FastaLimits {
    /// Residues per sequence / record.
    pub max_residues: usize,
    /// Records per FASTA file.
    pub max_records: usize,
}

impl Default for FastaLimits {
    fn default() -> Self {
        Self {
            max_residues: 100_000,
            max_records: 100_000,
        }
    }
}

/// Why a sequence could not be built, read or written.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum FastaError {
    /// A record (or the sequence argument) has no residues.
    EmptySequence {
        record: usize,
    },
    /// A letter that the flavor has no residue for. `line` is 1-based
    /// (0 for [`sequence_to_molecule`]), `column` is a 1-based char index.
    UnknownResidue {
        record: usize,
        line: usize,
        column: usize,
        letter: char,
    },
    /// Sequence text after a `*` stop marker.
    TextAfterStop {
        record: usize,
        line: usize,
    },
    /// Sequence lines before the first `>` header in a file that also has
    /// headers.
    SequenceBeforeHeader {
        line: usize,
    },
    TooManyResidues {
        record: usize,
        limit: usize,
    },
    TooManyRecords {
        limit: usize,
    },
    /// The molecule has no atoms with residue labels, so no sequence.
    NoResidues {
        molecule: usize,
    },
}

impl std::fmt::Display for FastaError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptySequence { record } => write!(f, "FASTA record {record} has no residues"),
            Self::UnknownResidue {
                record,
                line,
                column,
                letter,
            } => write!(
                f,
                "FASTA record {record}: no residue for letter {letter:?} (line {line}, column {column})"
            ),
            Self::TextAfterStop { record, line } => {
                write!(
                    f,
                    "FASTA record {record}: sequence continues after '*' (line {line})"
                )
            }
            Self::SequenceBeforeHeader { line } => {
                write!(
                    f,
                    "FASTA sequence line {line} comes before the first '>' header"
                )
            }
            Self::TooManyResidues { record, limit } => {
                write!(f, "FASTA record {record} exceeds {limit} residues")
            }
            Self::TooManyRecords { limit } => write!(f, "FASTA file exceeds {limit} records"),
            Self::NoResidues { molecule } => {
                write!(f, "molecule {molecule} has no atoms with residue labels")
            }
        }
    }
}

impl std::error::Error for FastaError {}

/// Build the molecule for a one-letter sequence, like RDKit's
/// `MolFromSequence`. Whitespace is ignored; a final `*` is accepted.
///
/// Every atom carries the residue properties listed in the
/// [module documentation](self) and the source reference
/// `(0, residue ordinal)`.
pub fn sequence_to_molecule(
    sequence: &str,
    flavor: SequenceFlavor,
) -> Result<AnnotatedMolecule, FastaError> {
    sequence_to_molecule_with_limits(sequence, flavor, &FastaLimits::default())
}

/// [`sequence_to_molecule`] with explicit limits.
pub fn sequence_to_molecule_with_limits(
    sequence: &str,
    flavor: SequenceFlavor,
    limits: &FastaLimits,
) -> Result<AnnotatedMolecule, FastaError> {
    let mut letters = Vec::new();
    let mut stopped = false;
    for (column, letter) in sequence.chars().enumerate() {
        push_letter(
            &mut letters,
            &mut stopped,
            letter,
            Position {
                record: 0,
                line: 0,
                column: column + 1,
            },
            flavor,
            limits,
        )?;
    }
    build::build(&letters, flavor, 0, 0)
}

/// Read every record of a FASTA file. Header lines start with `>` (the text
/// after it, trimmed, becomes `_Name`); lines starting with `;` are comments.
/// A file without any header is read as one untitled record.
pub fn read_annotated_fasta(
    input: &str,
    flavor: SequenceFlavor,
    input_id: u32,
) -> Result<Vec<AnnotatedMolecule>, FastaError> {
    read_annotated_fasta_with_limits(input, flavor, input_id, &FastaLimits::default())
}

/// [`read_annotated_fasta`] with explicit limits.
pub fn read_annotated_fasta_with_limits(
    input: &str,
    flavor: SequenceFlavor,
    input_id: u32,
    limits: &FastaLimits,
) -> Result<Vec<AnnotatedMolecule>, FastaError> {
    struct Record {
        title: Option<String>,
        letters: Vec<char>,
        stopped: bool,
    }
    let has_header = input.lines().any(|line| line.starts_with('>'));
    let mut records: Vec<Record> = Vec::new();
    if !has_header {
        records.push(Record {
            title: None,
            letters: Vec::new(),
            stopped: false,
        });
    }
    for (line_index, line) in input.lines().enumerate() {
        let line_number = line_index + 1;
        if let Some(title) = line.strip_prefix('>') {
            if records.len() >= limits.max_records {
                return Err(FastaError::TooManyRecords {
                    limit: limits.max_records,
                });
            }
            records.push(Record {
                title: Some(title.trim().to_string()),
                letters: Vec::new(),
                stopped: false,
            });
            continue;
        }
        if line.starts_with(';') || line.trim().is_empty() {
            continue;
        }
        let record_index = records.len().saturating_sub(1);
        let Some(record) = records.last_mut() else {
            return Err(FastaError::SequenceBeforeHeader { line: line_number });
        };
        for (column, letter) in line.chars().enumerate() {
            push_letter(
                &mut record.letters,
                &mut record.stopped,
                letter,
                Position {
                    record: record_index,
                    line: line_number,
                    column: column + 1,
                },
                flavor,
                limits,
            )?;
        }
    }
    records
        .into_iter()
        .enumerate()
        .map(|(index, record)| {
            let mut doc = build::build(&record.letters, flavor, input_id, index)?;
            if let Some(title) = record.title {
                doc.set_property(NAME_PROPERTY, title);
            }
            Ok(doc)
        })
        .collect()
}

#[derive(Clone, Copy)]
struct Position {
    record: usize,
    line: usize,
    column: usize,
}

fn push_letter(
    letters: &mut Vec<char>,
    stopped: &mut bool,
    letter: char,
    at: Position,
    flavor: SequenceFlavor,
    limits: &FastaLimits,
) -> Result<(), FastaError> {
    if letter.is_whitespace() {
        return Ok(());
    }
    if *stopped {
        return Err(FastaError::TextAfterStop {
            record: at.record,
            line: at.line,
        });
    }
    if letter == '*' {
        *stopped = true;
        return Ok(());
    }
    if build::template_for(letter, flavor).is_none() {
        return Err(FastaError::UnknownResidue {
            record: at.record,
            line: at.line,
            column: at.column,
            letter,
        });
    }
    if letters.len() >= limits.max_residues {
        return Err(FastaError::TooManyResidues {
            record: at.record,
            limit: limits.max_residues,
        });
    }
    letters.push(letter);
    Ok(())
}

/// One-letter sequence from residue labels, like RDKit's `MolToSequence`.
///
/// Atoms are visited in index order; a new residue starts whenever the
/// chain, residue number or residue name changes. Standard residue names
/// map to their letter, D-amino acids to the lower-case letter, unknown
/// names to `X`; terminal-phosphate `2PO` residues and unlabelled atoms add
/// nothing. Chains are concatenated without a separator. Returns an empty
/// string when no atom carries a residue name.
pub fn molecule_to_sequence(doc: &AnnotatedMolecule) -> String {
    let mut out = String::new();
    let mut previous: Option<(Option<&str>, Option<&str>, &str)> = None;
    for index in 0..doc.molecule().atom_count() {
        let atom = AtomIdx(index as u32);
        let Some(name) = doc.atom_property(atom, RESIDUE_NAME_PROPERTY) else {
            continue;
        };
        let key = (
            doc.atom_property(atom, CHAIN_ID_PROPERTY),
            doc.atom_property(atom, RESIDUE_NUMBER_PROPERTY),
            name,
        );
        if previous == Some(key) {
            continue;
        }
        previous = Some(key);
        if let Some(letter) = build::letter_for_residue(name.trim()) {
            out.push(letter);
        }
    }
    out
}

/// Write each document as one FASTA record (`>` + `_Name`, then the
/// sequence on one line), like RDKit's `MolToFASTA`. A document without
/// residue labels is refused with [`FastaError::NoResidues`].
///
/// [`AnnotatedWrite::omitted`] lists everything else the documents carry:
/// conformers, S-groups, molecule properties other than `_Name`, and atom
/// and bond properties other than the residue labels.
pub fn write_annotated_fasta(docs: &[AnnotatedMolecule]) -> Result<AnnotatedWrite, FastaError> {
    let mut text = String::new();
    let mut omitted = Vec::new();
    for (molecule, doc) in docs.iter().enumerate() {
        let sequence = molecule_to_sequence(doc);
        if sequence.is_empty() {
            return Err(FastaError::NoResidues { molecule });
        }
        text.push('>');
        text.push_str(doc.property(NAME_PROPERTY).unwrap_or(""));
        text.push('\n');
        text.push_str(&sequence);
        text.push('\n');
        collect_omissions(doc, &mut omitted);
    }
    Ok(AnnotatedWrite { text, omitted })
}

fn collect_omissions(doc: &AnnotatedMolecule, omitted: &mut Vec<Omission>) {
    let mut push = |omission: Omission| {
        if !omitted.contains(&omission) {
            omitted.push(omission);
        }
    };
    for index in 0..doc.conformers().len() {
        push(Omission::Conformer(index));
    }
    for index in 0..doc.sgroups().len() {
        push(Omission::SGroup(index));
    }
    for (key, _) in doc.properties() {
        if key != NAME_PROPERTY {
            push(Omission::Property(key.clone()));
        }
    }
    let residue_keys = [
        ATOM_NAME_PROPERTY,
        RESIDUE_NAME_PROPERTY,
        RESIDUE_NUMBER_PROPERTY,
        CHAIN_ID_PROPERTY,
    ];
    for index in 0..doc.molecule().atom_count() {
        for (key, _) in doc.atom_properties(AtomIdx(index as u32)) {
            if !residue_keys.contains(&key.as_str()) {
                push(Omission::AtomProperty(key.clone()));
            }
        }
    }
    for index in 0..doc.molecule().bond_count() {
        for (key, _) in doc.bond_properties(BondIdx(index as u32)) {
            push(Omission::BondProperty(key.clone()));
        }
    }
}

pub(crate) fn residue_source(input: u32, ordinal: usize) -> SourceRef {
    SourceRef {
        input,
        index: ordinal as u32,
    }
}
