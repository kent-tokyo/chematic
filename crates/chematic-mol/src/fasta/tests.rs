use chematic_core::Chirality;
use chematic_smiles::canonical_smiles;

use super::*;

fn canonical_of(smiles: &str) -> String {
    canonical_smiles(&chematic_smiles::parse(smiles).unwrap())
}

fn canonical_doc(doc: &AnnotatedMolecule) -> String {
    canonical_smiles(doc.molecule())
}

fn names(doc: &AnnotatedMolecule) -> Vec<&str> {
    (0..doc.molecule().atom_count())
        .map(|i| {
            doc.atom_property(AtomIdx(i as u32), ATOM_NAME_PROPERTY)
                .unwrap()
        })
        .collect()
}

#[test]
fn rdkit_flavor_numbers_map_onto_variants() {
    assert_eq!(
        SequenceFlavor::from_rdkit_flavor(0),
        Some(SequenceFlavor::Protein)
    );
    assert_eq!(
        SequenceFlavor::from_rdkit_flavor(1),
        Some(SequenceFlavor::ProteinLowercaseD)
    );
    assert_eq!(
        SequenceFlavor::from_rdkit_flavor(3),
        Some(SequenceFlavor::Rna {
            cap_5: true,
            cap_3: false
        })
    );
    assert_eq!(
        SequenceFlavor::from_rdkit_flavor(8),
        Some(SequenceFlavor::Dna {
            cap_5: false,
            cap_3: true
        })
    );
    assert_eq!(SequenceFlavor::from_rdkit_flavor(10), None);
}

/// SMILES below are RDKit 2026.09.2 `MolToSmiles(MolFromSequence(..))`.
#[test]
fn peptide_matches_rdkit_graph_and_atom_order() {
    let doc = sequence_to_molecule("ACG", SequenceFlavor::Protein).unwrap();
    assert_eq!(
        canonical_doc(&doc),
        canonical_of("C[C@H](N)C(=O)N[C@@H](CS)C(=O)NCC(=O)O")
    );
    assert_eq!(
        names(&doc),
        [
            "N", "CA", "C", "O", "CB", "N", "CA", "C", "O", "CB", "SG", "N", "CA", "C", "O", "OXT"
        ]
    );
    assert_eq!(
        doc.atom_property(AtomIdx(15), RESIDUE_NAME_PROPERTY),
        Some("GLY")
    );
    assert_eq!(
        doc.atom_property(AtomIdx(5), RESIDUE_NUMBER_PROPERTY),
        Some("2")
    );
    assert_eq!(doc.atom_property(AtomIdx(5), CHAIN_ID_PROPERTY), Some("A"));
    assert_eq!(doc.atom_source(AtomIdx(5)).map(|s| s.index), Some(1));
    assert_eq!(molecule_to_sequence(&doc), "ACG");
}

#[test]
fn lowercase_letters_are_l_or_d_by_flavor() {
    let l = sequence_to_molecule("a", SequenceFlavor::Protein).unwrap();
    let d = sequence_to_molecule("a", SequenceFlavor::ProteinLowercaseD).unwrap();
    assert_eq!(canonical_doc(&l), canonical_of("C[C@H](N)C(=O)O"));
    assert_eq!(canonical_doc(&d), canonical_of("C[C@@H](N)C(=O)O"));
    assert_eq!(
        d.atom_property(AtomIdx(0), RESIDUE_NAME_PROPERTY),
        Some("DAL")
    );
    assert_eq!(molecule_to_sequence(&l), "A");
    assert_eq!(molecule_to_sequence(&d), "a");
}

#[test]
fn nucleic_acids_and_caps_match_rdkit() {
    let rna = sequence_to_molecule(
        "A",
        SequenceFlavor::Rna {
            cap_5: false,
            cap_3: false,
        },
    )
    .unwrap();
    assert_eq!(
        canonical_doc(&rna),
        canonical_of("Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O")
    );
    let both = sequence_to_molecule(
        "A",
        SequenceFlavor::Rna {
            cap_5: true,
            cap_3: true,
        },
    )
    .unwrap();
    assert_eq!(
        canonical_doc(&both),
        canonical_of("Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)O)[C@@H](OP(=O)(O)O)[C@H]1O")
    );
    assert_eq!(names(&both)[..2], ["OP3", "P"]);
    let last = AtomIdx(both.molecule().atom_count() as u32 - 1);
    assert_eq!(both.atom_property(last, RESIDUE_NAME_PROPERTY), Some("2PO"));
    assert_eq!(molecule_to_sequence(&both), "A");
    let dna = sequence_to_molecule(
        "T",
        SequenceFlavor::Dna {
            cap_5: false,
            cap_3: false,
        },
    )
    .unwrap();
    assert_eq!(
        canonical_doc(&dna),
        canonical_of("Cc1cn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]c1=O")
    );
    assert_eq!(
        dna.atom_property(AtomIdx(0), RESIDUE_NAME_PROPERTY),
        Some("DT")
    );
}

#[test]
fn every_residue_builds_with_its_stereocentres() {
    let protein = "ACDEFGHIKLMNPQRSTVWY";
    let doc = sequence_to_molecule(protein, SequenceFlavor::Protein).unwrap();
    let chiral = doc
        .molecule()
        .atoms()
        .filter(|(_, atom)| atom.chirality != Chirality::None)
        .count();
    // Every residue but glycine has a chiral CA; Ile and Thr add a CB.
    assert_eq!(chiral, 19 + 2);
    assert_eq!(molecule_to_sequence(&doc), protein);
    let d =
        sequence_to_molecule(&protein.to_lowercase(), SequenceFlavor::ProteinLowercaseD).unwrap();
    assert_eq!(
        molecule_to_sequence(&d),
        protein.to_lowercase().replace('g', "G")
    );
    for flavor in 2..10 {
        let flavor = SequenceFlavor::from_rdkit_flavor(flavor).unwrap();
        let doc = sequence_to_molecule("ACGTU", flavor).unwrap();
        assert_eq!(molecule_to_sequence(&doc), "ACGTU");
    }
}

#[test]
fn sequence_ignores_whitespace_and_accepts_a_final_stop() {
    let spaced = sequence_to_molecule(" A C\tD *", SequenceFlavor::Protein).unwrap();
    let plain = sequence_to_molecule("ACD", SequenceFlavor::Protein).unwrap();
    assert_eq!(canonical_doc(&spaced), canonical_doc(&plain));
    assert_eq!(
        sequence_to_molecule("A*C", SequenceFlavor::Protein).unwrap_err(),
        FastaError::TextAfterStop { record: 0, line: 0 }
    );
}

#[test]
fn unknown_letters_and_empty_sequences_are_refused() {
    assert_eq!(
        sequence_to_molecule("AXD", SequenceFlavor::Protein).unwrap_err(),
        FastaError::UnknownResidue {
            record: 0,
            line: 0,
            column: 2,
            letter: 'X'
        }
    );
    let rna = SequenceFlavor::Rna {
        cap_5: false,
        cap_3: false,
    };
    assert!(matches!(
        sequence_to_molecule("ACF", rna),
        Err(FastaError::UnknownResidue { letter: 'F', .. })
    ));
    assert_eq!(
        sequence_to_molecule("  ", SequenceFlavor::Protein).unwrap_err(),
        FastaError::EmptySequence { record: 0 }
    );
    let limits = FastaLimits {
        max_residues: 2,
        ..FastaLimits::default()
    };
    assert_eq!(
        sequence_to_molecule_with_limits("ACD", SequenceFlavor::Protein, &limits).unwrap_err(),
        FastaError::TooManyResidues {
            record: 0,
            limit: 2
        }
    );
}

#[test]
fn reads_every_record_with_titles_and_comments() {
    let text = ">sp|P1| first one\r\nAC\nDE\n; a comment\n\n>second\nG G\n";
    let docs = read_annotated_fasta(text, SequenceFlavor::Protein, 7).unwrap();
    assert_eq!(docs.len(), 2);
    assert_eq!(docs[0].property(NAME_PROPERTY), Some("sp|P1| first one"));
    assert_eq!(molecule_to_sequence(&docs[0]), "ACDE");
    assert_eq!(docs[1].property(NAME_PROPERTY), Some("second"));
    assert_eq!(molecule_to_sequence(&docs[1]), "GG");
    assert_eq!(docs[1].atom_source(AtomIdx(0)).map(|s| s.input), Some(7));
    let untitled = read_annotated_fasta("AC\n", SequenceFlavor::Protein, 0).unwrap();
    assert_eq!(untitled.len(), 1);
    assert_eq!(untitled[0].property(NAME_PROPERTY), None);
}

#[test]
fn malformed_files_are_refused_with_positions() {
    assert_eq!(
        read_annotated_fasta("AC\n>x\nAC\n", SequenceFlavor::Protein, 0).unwrap_err(),
        FastaError::SequenceBeforeHeader { line: 1 }
    );
    assert_eq!(
        read_annotated_fasta(">x\nAC\nA1\n", SequenceFlavor::Protein, 0).unwrap_err(),
        FastaError::UnknownResidue {
            record: 0,
            line: 3,
            column: 2,
            letter: '1'
        }
    );
    assert_eq!(
        read_annotated_fasta(">x\nAC\n>y\n", SequenceFlavor::Protein, 0).unwrap_err(),
        FastaError::EmptySequence { record: 1 }
    );
    let limits = FastaLimits {
        max_records: 1,
        ..FastaLimits::default()
    };
    assert_eq!(
        read_annotated_fasta_with_limits(">a\nA\n>b\nA\n", SequenceFlavor::Protein, 0, &limits)
            .unwrap_err(),
        FastaError::TooManyRecords { limit: 1 }
    );
}

#[test]
fn writes_records_like_rdkit_and_reports_omissions() {
    let docs = read_annotated_fasta(">pep\nACDE\n>two\nGG\n", SequenceFlavor::Protein, 0).unwrap();
    let written = write_annotated_fasta(&docs).unwrap();
    assert_eq!(written.text, ">pep\nACDE\n>two\nGG\n");
    assert!(written.omitted.is_empty());

    let mut doc = sequence_to_molecule("AC", SequenceFlavor::Protein).unwrap();
    doc.set_property("source", "test");
    doc.set_atom_property(AtomIdx(0), "note", "x");
    let written = write_annotated_fasta(&[doc]).unwrap();
    assert_eq!(written.text, ">\nAC\n");
    assert_eq!(
        written.omitted,
        [
            Omission::Property("source".into()),
            Omission::AtomProperty("note".into())
        ]
    );

    let plain = AnnotatedMolecule::new(chematic_smiles::parse("CCO").unwrap(), 0);
    assert_eq!(molecule_to_sequence(&plain), "");
    assert_eq!(
        write_annotated_fasta(&[plain]).unwrap_err(),
        FastaError::NoResidues { molecule: 0 }
    );
}

#[test]
fn unknown_residue_names_become_x() {
    let mut doc = sequence_to_molecule("ACD", SequenceFlavor::Protein).unwrap();
    for index in 0..doc.molecule().atom_count() {
        let atom = AtomIdx(index as u32);
        if doc.atom_property(atom, RESIDUE_NUMBER_PROPERTY) == Some("2") {
            doc.set_atom_property(atom, RESIDUE_NAME_PROPERTY, "XYZ");
        }
    }
    assert_eq!(molecule_to_sequence(&doc), "AXD");
}

#[test]
fn errors_display_and_more_omissions() {
    let messages = [
        FastaError::EmptySequence { record: 0 }.to_string(),
        FastaError::UnknownResidue {
            record: 1,
            line: 2,
            column: 3,
            letter: 'X',
        }
        .to_string(),
        FastaError::TextAfterStop { record: 0, line: 4 }.to_string(),
        FastaError::SequenceBeforeHeader { line: 1 }.to_string(),
        FastaError::TooManyResidues {
            record: 0,
            limit: 5,
        }
        .to_string(),
        FastaError::TooManyRecords { limit: 2 }.to_string(),
        FastaError::NoResidues { molecule: 3 }.to_string(),
    ];
    assert!(messages[1].contains("'X'") && messages[1].contains("column 3"));
    assert!(messages.iter().all(|m| !m.is_empty()));

    let mut doc = sequence_to_molecule("G", SequenceFlavor::Protein).unwrap();
    let n = doc.molecule().atom_count();
    doc.add_conformer(chematic_core::annotated::Conformer {
        is_3d: true,
        points: vec![[0.0; 3]; n],
    })
    .unwrap();
    doc.set_bond_property(chematic_core::BondIdx(0), "order_note", "x");
    let written = write_annotated_fasta(&[doc]).unwrap();
    assert_eq!(
        written.omitted,
        [
            Omission::Conformer(0),
            Omission::BondProperty("order_note".into())
        ]
    );
}
