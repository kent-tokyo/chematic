
use super::*;

#[path = "sdf/tests/dataset_tests.rs"]
mod dataset_tests;
#[path = "sdf/tests/reader_limit_tests.rs"]
mod reader_limit_tests;

const MOL_A: &str = "\
mol_a
  chematic

  2  1  0  0  0  0  0  0  0  0  0 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
";

const MOL_B: &str = "\
mol_b
  chematic

  3  2  0  0  0  0  0  0  0  0  0 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  0
M  END
";

fn two_mol_sdf() -> String {
    format!("{MOL_A}$$$$\n{MOL_B}$$$$\n")
}

#[test]
fn test_sdf_reader_two_molecules() {
    let sdf = two_mol_sdf();
    let results: Vec<_> = SdfReader::new(&sdf).collect();
    assert_eq!(results.len(), 2);
    let (mol_a, meta_a) = results[0].as_ref().expect("mol_a parse");
    let (mol_b, meta_b) = results[1].as_ref().expect("mol_b parse");
    assert_eq!(mol_a.atom_count(), 2);
    assert_eq!(mol_a.bond_count(), 1);
    assert_eq!(meta_a.name, "mol_a");
    assert_eq!(mol_b.atom_count(), 3);
    assert_eq!(mol_b.bond_count(), 2);
    assert_eq!(meta_b.name, "mol_b");
}

#[test]
fn test_parse_sdf_all() {
    let sdf = two_mol_sdf();
    let mols = parse_sdf(&sdf).expect("parse_sdf");
    assert_eq!(mols.len(), 2);
}

#[test]
fn test_sdf_reader_stops_on_error() {
    // Second molecule has a bad counts line; parse_sdf should return Err.
    let bad_sdf = format!("{MOL_A}$$$$\nbad\n  prog\n\n  X  Y\nM  END\n$$$$\n");
    let result = parse_sdf(&bad_sdf);
    assert!(result.is_err());
}

#[test]
fn test_sdf_reader_names_preserved() {
    let sdf = two_mol_sdf();
    let mols = parse_sdf(&sdf).expect("parse");
    assert_eq!(mols[0].1.name, "mol_a");
    assert_eq!(mols[1].1.name, "mol_b");
}

#[test]
fn test_sdf_with_data_fields() {
    // SDF with data fields between M  END and $$$$ — should be ignored.
    let sdf_with_data = format!("{MOL_A}> <MW>\n44.0\n\n$$$$\n");
    let results: Vec<_> = SdfReader::new(&sdf_with_data).collect();
    assert_eq!(results.len(), 1);
    let (mol, _) = results[0].as_ref().expect("parse");
    assert_eq!(mol.atom_count(), 2);
}

#[test]
fn test_sdf_reader_reports_truncated_large_count_record() {
    let bad_sdf = "\
max_atoms
  chematic

999  0  0  0  0  0  0  0  0  0  0 V2000
$$$$
";
    let mut reader = SdfReader::new(bad_sdf);
    assert!(matches!(
        reader.next(),
        Some(Err(MolParseError::UnexpectedEnd))
    ));
    assert!(reader.next().is_none());
    assert!(matches!(
        parse_sdf(bad_sdf),
        Err(MolParseError::UnexpectedEnd)
    ));
}

#[test]
fn test_sdf_file_reader_streaming() {
    // Use Cursor<Vec<u8>> as an in-memory BufRead to avoid touching the filesystem.
    use std::io::{BufReader, Cursor};
    let sdf = two_mol_sdf();
    let cursor = Cursor::new(sdf.into_bytes());
    let records: Vec<_> = SdfFileReader::new(BufReader::new(cursor))
        .filter_map(|r| r.ok())
        .collect();
    assert_eq!(records.len(), 2);
    assert_eq!(records[0].mol.atom_count(), 2); // mol_a: 2 C atoms
    assert_eq!(records[1].mol.atom_count(), 3); // mol_b: C, N, O
}

#[test]
fn file_backed_reader_matches_in_memory_parse_contract() {
    use std::io::{BufReader, Cursor};

    let sdf = two_mol_sdf();
    let in_memory = parse_sdf_with_limits(&sdf, SdfParseLimits::default()).unwrap();
    let streamed: Vec<_> = SdfFileReader::new(BufReader::new(Cursor::new(sdf.into_bytes())))
        .map(|result| result.expect("streamed record"))
        .collect();

    assert_eq!(streamed.len(), in_memory.len());
    for (streamed, (memory_mol, memory_meta)) in streamed.iter().zip(in_memory.iter()) {
        assert_eq!(streamed.mol.atom_count(), memory_mol.atom_count());
        assert_eq!(streamed.mol.bond_count(), memory_mol.bond_count());
        for ((streamed_idx, streamed_atom), (memory_idx, memory_atom)) in
            streamed.mol.atoms().zip(memory_mol.atoms())
        {
            assert_eq!(streamed_idx, memory_idx);
            assert_eq!(streamed_atom, memory_atom);
        }
        for ((streamed_idx, streamed_bond), (memory_idx, memory_bond)) in
            streamed.mol.bonds().zip(memory_mol.bonds())
        {
            assert_eq!(streamed_idx, memory_idx);
            assert_eq!(streamed_bond, memory_bond);
        }
        assert_eq!(&streamed.meta, memory_meta);
        assert!(streamed.properties.is_empty());
    }
}

#[test]
fn sdf_batch_reader_preserves_order_and_progress() {
    use std::io::{BufReader, Cursor};

    let sdf = format!("{MOL_A}$$$$\n{MOL_B}$$$$\n{MOL_A}$$$$\n");
    let mut reader = SdfBatchReader::new(BufReader::new(Cursor::new(sdf)), 2);

    assert_eq!(reader.progress().status, "running");
    let first = reader.next().expect("first batch");
    assert_eq!(first.sequence, 0);
    assert_eq!(first.len(), 2);
    assert_eq!(first.records[0].as_ref().unwrap().meta.name, "mol_a");
    assert_eq!(first.records[1].as_ref().unwrap().meta.name, "mol_b");
    assert_eq!(reader.progress().records_emitted, 2);

    let second = reader.next().expect("second batch");
    assert_eq!(second.sequence, 1);
    assert_eq!(second.len(), 1);
    assert_eq!(second.records[0].as_ref().unwrap().meta.name, "mol_a");
    assert_eq!(reader.progress().status, "complete");
    assert_eq!(reader.progress().batches_emitted, 2);
    assert!(reader.next().is_none());
}

#[test]
fn sdf_batch_reader_retains_rejected_record_positions() {
    use std::io::{BufReader, Cursor};

    let malformed = "broken\n  prog\n\n  NOTNUM  0  0 V2000\nM  END\n";
    let sdf = format!("{MOL_A}$$$$\n{malformed}$$$$\n{MOL_B}$$$$\n");
    let batch = SdfBatchReader::new(BufReader::new(Cursor::new(sdf)), 3)
        .next()
        .expect("batch");
    assert!(batch.records[0].is_ok());
    assert!(batch.records[1].is_err());
    assert!(batch.records[2].is_ok());
}

#[test]
fn sdf_batch_reader_cancels_at_batch_boundary() {
    use std::io::{BufReader, Cursor};

    let sdf = format!("{MOL_A}$$$$\n{MOL_B}$$$$\n");
    let mut reader = SdfBatchReader::new(BufReader::new(Cursor::new(sdf)), 1);
    assert_eq!(reader.next().unwrap().len(), 1);
    reader.cancel();
    assert!(reader.next().is_none());
    assert!(reader.is_cancelled());
    let json: serde_json::Value = serde_json::from_str(&reader.manifest_json()).unwrap();
    assert_eq!(json["schema_version"], 1);
    assert_eq!(json["status"], "cancelled");
    assert_eq!(json["records_emitted"], 1);
    assert_eq!(json["batches_emitted"], 1);
}

#[test]
fn file_reader_direct_append_preserves_chunk_and_delimiter_boundaries() {
    use std::io::{BufReader, Cursor};
    for newline in ["\n", "\r\n"] {
        for terminated in [false, true] {
            let mut input = format!("$$$$\n{MOL_A}> <label>\n分子\n\n$$$$\n{MOL_B}");
            if terminated {
                input.push_str("$$$$\n");
            }
            input = input.replace('\n', newline);
            for capacity in [1, 2, 3, 7, 8192] {
                for diagnostics in [false, true] {
                    let reader = BufReader::with_capacity(capacity, Cursor::new(input.as_bytes()));
                    let mut records = SdfFileReader::with_limits_and_diagnostics(
                        reader,
                        SdfParseLimits::default(),
                        diagnostics,
                    );
                    let first = records.next().unwrap().unwrap();
                    assert_eq!(first.meta.name, "mol_a");
                    assert_eq!(first.mol.atom_count(), 2);
                    assert_eq!(
                        first.properties.get("label").map(String::as_str),
                        Some("分子")
                    );
                    let second = records.next().unwrap().unwrap();
                    assert_eq!(second.meta.name, "mol_b");
                    assert_eq!(second.mol.atom_count(), 3);
                    assert!(records.next().is_none());
                    assert!(records.next().is_none());
                }
            }
        }
    }
    let input = format!("{MOL_A}$$$$\n");
    for overflow in [false, true] {
        let limits = SdfParseLimits {
            max_record_bytes: MOL_A.len(), // delimiter excluded
            max_input_bytes: input.len() - usize::from(overflow), // delimiter included
            ..SdfParseLimits::default()
        };
        let mut reader = SdfFileReader::with_limits(Cursor::new(input.as_bytes()), limits);
        let result = reader.next().unwrap();
        if overflow {
            assert!(matches!(result, Err(MolParseError::ResourceLimit {
                    resource: "input bytes", actual, limit
                }) if actual == input.len() && limit == input.len() - 1));
        } else {
            assert!(result.is_ok());
        }
        assert!(reader.next().is_none());
    }
}

#[test]
fn sdf_file_reader_rejects_invalid_utf8_record() {
    use std::io::{BufReader, Cursor};

    let mut input = MOL_A.as_bytes().to_vec();
    input.extend_from_slice(b"> <bad>\nvalue ");
    input.push(0xff);
    input.extend_from_slice(b"\n\n$$$$\n");

    let mut reader = SdfFileReader::fast(BufReader::new(Cursor::new(input)));
    assert!(matches!(reader.next(), Some(Err(MolParseError::Io(_)))));
    assert!(reader.next().is_none());
}

#[test]
fn fast_sdf_file_reader_keeps_strict_z_validation() {
    use std::io::{BufReader, Cursor};

    let malformed = MOL_A.replacen(
        "    0.0000    0.0000    0.0000 C",
        "    0.0000    0.0000       NaN C",
        1,
    );
    let result = SdfFileReader::fast(BufReader::new(Cursor::new(malformed.into_bytes())))
        .next()
        .expect("one record");
    assert!(matches!(result, Err(MolParseError::InvalidAtomLine { .. })));
}

#[test]
fn test_sdf_file_reader_skips_empty_block() {
    use std::io::{BufReader, Cursor};
    let sdf = format!("$$$$\n{MOL_A}$$$$\n");
    let cursor = Cursor::new(sdf.into_bytes());
    let records: Vec<_> = SdfFileReader::new(BufReader::new(cursor))
        .filter_map(|r| r.ok())
        .collect();
    assert_eq!(records.len(), 1);
}

#[test]
fn test_sdf_file_reader_enforces_resource_limits() {
    use std::io::{BufReader, Cursor};

    let limits = SdfParseLimits {
        max_record_bytes: 8,
        ..SdfParseLimits::default()
    };
    let result = SdfFileReader::with_limits(BufReader::new(Cursor::new(MOL_A.as_bytes())), limits)
        .next()
        .unwrap();
    assert!(matches!(
        result,
        Err(MolParseError::ResourceLimit {
            resource: "record bytes",
            ..
        })
    ));

    let limits = SdfParseLimits {
        max_records: 1,
        ..SdfParseLimits::default()
    };
    let input = format!("{MOL_A}$$$$\n{MOL_B}$$$$\n");
    let mut reader =
        SdfFileReader::with_limits(BufReader::new(Cursor::new(input.into_bytes())), limits);
    assert!(reader.next().unwrap().is_ok());
    assert!(matches!(
        reader.next().unwrap(),
        Err(MolParseError::ResourceLimit {
            resource: "records",
            ..
        })
    ));

    let limits = SdfParseLimits {
        max_line_bytes: 8,
        ..SdfParseLimits::default()
    };
    let result = SdfFileReader::with_limits(BufReader::new(Cursor::new(MOL_A.as_bytes())), limits)
        .next()
        .unwrap();
    assert!(matches!(
        result,
        Err(MolParseError::ResourceLimit {
            resource: "line bytes",
            ..
        })
    ));
}

#[test]
fn test_sdf_record_reader_enforces_limits_without_recursive_skip() {
    let input = format!("$$$$\n{}$$$$\n", MOL_A);
    let mut reader = SdfRecordReader::with_limits(
        &input,
        SdfParseLimits {
            max_records: 0,
            ..SdfParseLimits::default()
        },
    );
    assert!(matches!(
        reader.next(),
        Some(Err(MolParseError::ResourceLimit {
            resource: "records",
            ..
        }))
    ));

    let mut reader = SdfRecordReader::with_limits(
        &input,
        SdfParseLimits {
            max_input_bytes: 8,
            ..SdfParseLimits::default()
        },
    );
    assert!(matches!(
        reader.next(),
        Some(Err(MolParseError::ResourceLimit {
            resource: "input bytes",
            ..
        }))
    ));
}

#[test]
fn test_parse_sdf_with_limits_uses_bounded_record_path() {
    let input = two_mol_sdf();
    let result = parse_sdf_with_limits(
        &input,
        SdfParseLimits {
            max_records: 1,
            ..SdfParseLimits::default()
        },
    );
    assert!(matches!(
        result,
        Err(MolParseError::ResourceLimit {
            resource: "records",
            ..
        })
    ));

    let result = parse_sdf_with_limits(
        &input,
        SdfParseLimits {
            max_record_bytes: 8,
            ..SdfParseLimits::default()
        },
    );
    assert!(matches!(
        result,
        Err(MolParseError::ResourceLimit {
            resource: "record bytes",
            ..
        })
    ));
}

#[test]
fn test_sdf_file_reader_malformed_record_yields_err() {
    use std::io::{BufReader, Cursor};

    // 3-record SDF: valid, malformed (bad atom count line), valid
    let malformed = "broken\n  prog\n\n  NOTNUM  0  0 V2000\nM  END\n";
    let sdf = format!("{MOL_A}$$$$\n{malformed}$$$$\n{MOL_B}$$$$\n");
    let cursor = Cursor::new(sdf.into_bytes());
    let results: Vec<_> = SdfFileReader::new(BufReader::new(cursor)).collect();

    // Three items: Ok, Err, Ok
    assert_eq!(results.len(), 3);
    assert!(results[0].is_ok(), "first record should be ok");
    assert!(
        results[1].is_err(),
        "second record should be err (malformed)"
    );
    assert!(results[2].is_ok(), "third record should be ok");
}

// ── Issue #171: blank MOL name line must not be eaten as inter-record
// padding ──────────────────────────────────────────────────────────────
// Fixture generated by a live RDKit 2026.03.3 oracle:
//   AllChem.Compute2DCoords(Chem.MolFromSmiles("CC")); Chem.MolToMolBlock(mol)
// RDKit's own MolToMolBlock leaves the name line blank for an unnamed
// molecule -- this is the literal, spec-legal shape that previously broke
// SdfReader/SdfRecordReader (see issue #171's repro).
const MOL_BLANK_NAME: &str = "\
\n     RDKit          2D\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n   -0.7500    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    0.7500   -0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\nM  END\n";

fn crlf(s: &str) -> String {
    s.replace('\n', "\r\n")
}

#[test]
fn test_sdf_reader_blank_name_first_record() {
    let sdf = format!("{MOL_BLANK_NAME}$$$$\n{MOL_A}$$$$\n");
    let results: Vec<_> = SdfReader::new(&sdf).collect();
    assert_eq!(results.len(), 2);
    let (mol0, meta0) = results[0].as_ref().expect("blank-name record parse");
    assert_eq!(meta0.name, "");
    assert_eq!(mol0.atom_count(), 2);
    let (mol1, meta1) = results[1].as_ref().expect("mol_a parse");
    assert_eq!(meta1.name, "mol_a");
    assert_eq!(mol1.atom_count(), 2);
}

#[test]
fn test_sdf_reader_blank_name_middle_record() {
    let sdf = format!("{MOL_A}$$$$\n{MOL_BLANK_NAME}$$$$\n{MOL_B}$$$$\n");
    let results: Vec<_> = SdfReader::new(&sdf).collect();
    assert_eq!(results.len(), 3);
    assert_eq!(results[0].as_ref().expect("mol_a").1.name, "mol_a");
    let (mol1, meta1) = results[1].as_ref().expect("blank-name record parse");
    assert_eq!(meta1.name, "");
    assert_eq!(mol1.atom_count(), 2);
    assert_eq!(results[2].as_ref().expect("mol_b").1.name, "mol_b");
}

#[test]
fn test_sdf_reader_blank_name_last_record() {
    let sdf = format!("{MOL_A}$$$$\n{MOL_BLANK_NAME}$$$$\n");
    let results: Vec<_> = SdfReader::new(&sdf).collect();
    assert_eq!(results.len(), 2);
    assert_eq!(results[0].as_ref().expect("mol_a").1.name, "mol_a");
    let (mol1, meta1) = results[1].as_ref().expect("blank-name record parse");
    assert_eq!(meta1.name, "");
    assert_eq!(mol1.atom_count(), 2);
}

#[test]
fn test_sdf_reader_blank_name_crlf() {
    let sdf = crlf(&format!("{MOL_A}$$$$\n{MOL_BLANK_NAME}$$$$\n{MOL_B}$$$$\n"));
    let results: Vec<_> = SdfReader::new(&sdf).collect();
    assert_eq!(results.len(), 3);
    let (mol1, meta1) = results[1].as_ref().expect("blank-name record parse (CRLF)");
    assert_eq!(meta1.name, "");
    assert_eq!(mol1.atom_count(), 2);
}

#[test]
fn test_sdf_record_reader_blank_name_first_middle_last() {
    // first
    let sdf_first = format!("{MOL_BLANK_NAME}$$$$\n{MOL_A}$$$$\n");
    let recs: Vec<_> = SdfRecordReader::new(&sdf_first)
        .map(|r| r.expect("parse"))
        .collect();
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].meta.name, "");
    assert_eq!(recs[0].mol.atom_count(), 2);

    // middle
    let sdf_middle = format!("{MOL_A}$$$$\n{MOL_BLANK_NAME}$$$$\n{MOL_B}$$$$\n");
    let recs: Vec<_> = SdfRecordReader::new(&sdf_middle)
        .map(|r| r.expect("parse"))
        .collect();
    assert_eq!(recs.len(), 3);
    assert_eq!(recs[1].meta.name, "");
    assert_eq!(recs[1].mol.atom_count(), 2);

    // last
    let sdf_last = format!("{MOL_A}$$$$\n{MOL_BLANK_NAME}$$$$\n");
    let recs: Vec<_> = SdfRecordReader::new(&sdf_last)
        .map(|r| r.expect("parse"))
        .collect();
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[1].meta.name, "");
    assert_eq!(recs[1].mol.atom_count(), 2);
}

#[test]
fn test_sdf_reader_malformed_input_recovery_unaffected() {
    // Existing malformed-input behavior (bad counts line) must still
    // error, confirming the blank-line-skip removal didn't loosen error
    // recovery. Same shape as test_sdf_reader_stops_on_error.
    let bad_sdf = format!("{MOL_A}$$$$\nbad\n  prog\n\n  X  Y\nM  END\n$$$$\n");
    assert!(parse_sdf(&bad_sdf).is_err());
}

// ── stereo diagnostics: direct parse vs. SDF supplier ────────────────

/// A valid CHFClBr wedge block, generated via the crate's own writer
/// (not hand-typed fixed-width text) so column layout can't drift from
/// what the parser actually expects.
fn wedge_mol_block() -> String {
    use crate::mol2000::{MolMetadata, write_mol_with_coords};
    use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Single).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let mol = b.build();
    let coords = vec![
        (0.0, 0.0),
        (-1.0, 0.4),
        (0.9, 0.7),
        (-0.5, -1.1),
        (0.8, -0.6),
    ];
    write_mol_with_coords(&mol, &MolMetadata::default().with_name("wedge"), &coords)
}

/// A contradictory-wedge CHFClBr block (two disagreeing wedges) --
/// same shape used by `chematic_perception::stereo2d_local`'s own
/// `contradictory_wedges_no_assignment` fixture.
fn contradictory_mol_block() -> String {
    use crate::mol2000::{MolMetadata, write_mol_with_coords};
    use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Atom::new(Element::C));
    let f = b.add_atom(Atom::new(Element::F));
    let cl = b.add_atom(Atom::new(Element::CL));
    let br = b.add_atom(Atom::new(Element::BR));
    let i = b.add_atom(Atom::new(Element::I));
    b.add_bond(c, f, BondOrder::Up).unwrap();
    b.add_bond(c, cl, BondOrder::Up).unwrap();
    b.add_bond(c, br, BondOrder::Single).unwrap();
    b.add_bond(c, i, BondOrder::Single).unwrap();
    let mol = b.build();
    let coords = vec![
        (0.0, 0.0),
        (-1.0, 0.4),
        (0.9, 0.7),
        (-0.5, -1.1),
        (0.8, -0.6),
    ];
    write_mol_with_coords(&mol, &MolMetadata::default().with_name("bad"), &coords)
}

#[test]
fn sdf_record_reader_valid_wedge_matches_direct_parse() {
    let block = wedge_mol_block();
    let direct = read_mol_with_diagnostics(&block).expect("direct parse");
    assert!(direct.stereo_diagnostics.is_empty());

    let sdf = format!("{block}$$$$\n");
    let rec = SdfRecordReader::new(&sdf)
        .next()
        .expect("one record")
        .expect("parse ok");
    assert!(rec.stereo_diagnostics.is_empty());
    assert_eq!(
        rec.mol.atom(chematic_core::AtomIdx(0)).chirality,
        direct.mol.atom(chematic_core::AtomIdx(0)).chirality
    );
}

#[test]
fn sdf_record_reader_contradictory_wedge_diagnostic_matches_direct_parse() {
    let block = contradictory_mol_block();
    let direct = read_mol_with_diagnostics(&block).expect("direct parse");
    assert_eq!(direct.stereo_diagnostics.len(), 1);

    let sdf = format!("{block}$$$$\n");
    let rec = SdfRecordReader::new(&sdf)
        .next()
        .expect("one record")
        .expect("parse ok");
    assert_eq!(rec.stereo_diagnostics, direct.stereo_diagnostics);
}

#[test]
fn sdf_file_reader_diagnostics_match_direct_parse() {
    use std::io::{BufReader, Cursor};

    let block = contradictory_mol_block();
    let direct = read_mol_with_diagnostics(&block).expect("direct parse");

    let sdf = format!("{block}$$$$\n");
    let cursor = Cursor::new(sdf.into_bytes());
    let rec = SdfFileReader::new(BufReader::new(cursor))
        .next()
        .expect("one record")
        .expect("parse ok");
    assert_eq!(rec.stereo_diagnostics, direct.stereo_diagnostics);
}
