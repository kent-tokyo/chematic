use super::*;

const GOOD: &str = "ethanol
  test

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
> <ID>
1

$$$$
";

/// Five-valent carbon.
const BAD_VALENCE: &str = "pentavalent
  test

  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.5000    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  1  3  1  0
  1  4  1  0
  1  5  1  0
  1  6  1  0
M  END
$$$$
";

/// A five-membered all-aromatic carbon ring (cannot be kekulized).
const BAD_KEKULE: &str = "c1cccc1
  test

  5  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.5000    1.6000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.3000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  4  0
  2  3  4  0
  3  4  4  0
  4  5  4  0
  5  1  4  0
M  END
$$$$
";

const MALFORMED: &str = "broken
  test

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
$$$$
";

fn run(input: &str) -> Vec<ValidatedSdfRecord> {
    SdfValidator::new(
        std::io::Cursor::new(input.as_bytes()),
        SdfValidateOptions::default(),
    )
    .collect()
}

#[test]
fn classifies_records_and_continues_after_errors() {
    let input = format!("{GOOD}{MALFORMED}{BAD_VALENCE}{GOOD}{BAD_KEKULE}{GOOD}");
    let records = run(&input);
    let statuses: Vec<_> = records.iter().map(|r| r.status).collect();
    assert_eq!(
        statuses,
        [
            SdfRecordStatus::Accepted,
            SdfRecordStatus::Rejected,
            SdfRecordStatus::Rejected,
            SdfRecordStatus::Accepted,
            SdfRecordStatus::Rejected,
            SdfRecordStatus::Accepted,
        ]
    );
    assert_eq!(records[1].issues[0].code, "malformed_record");
    assert_eq!(records[2].issues[0].code, "invalid_valence");
    assert_eq!(records[2].issues[0].atoms, vec![0]);
    assert_eq!(records[4].issues[0].code, "kekulization_failure");
    assert_eq!(records[4].issues[0].atoms, vec![0, 1, 2, 3, 4]);
    assert_eq!(records[1].name, "broken");
    // Positions are absolute.
    let good_lines = GOOD.lines().count();
    assert_eq!(records[1].first_line, good_lines + 1);
    assert_eq!(records[1].byte_offset, GOOD.len() as u64);
    let line = records[1].issues[0].line.unwrap();
    assert!(
        line > good_lines && line <= good_lines + MALFORMED.lines().count(),
        "{line}"
    );
}

#[test]
fn raw_bytes_reconstruct_the_input() {
    let input = format!("\n\n{GOOD}\n{MALFORMED}{BAD_VALENCE}\r\n\n{GOOD}   \n");
    let records = run(&input);
    assert_eq!(records.len(), 4);
    let joined: Vec<u8> = records.iter().flat_map(|r| r.raw.clone()).collect();
    assert_eq!(String::from_utf8(joined).unwrap(), input);
    let mut offset = 0u64;
    for r in &records {
        assert_eq!(r.byte_offset, offset);
        offset += r.raw.len() as u64;
    }
}

#[test]
fn missing_terminator_is_a_warning() {
    let input = GOOD.trim_end_matches("$$$$\n");
    let records = run(input);
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].status, SdfRecordStatus::AcceptedWithWarnings);
    assert_eq!(records[0].issues[0].code, "missing_terminator");
}

#[test]
fn oversized_record_is_rejected_and_skipped() {
    let input = format!("{BAD_VALENCE}{GOOD}");
    let options = SdfValidateOptions {
        max_record_bytes: 500,
        ..Default::default()
    };
    let records: Vec<_> =
        SdfValidator::new(std::io::Cursor::new(input.as_bytes()), options).collect();
    assert_eq!(records[0].issues[0].code, "resource_limit");
    assert_eq!(records[1].status, SdfRecordStatus::Accepted);
}

#[test]
fn chemistry_checks_can_be_disabled() {
    let options = SdfValidateOptions {
        chemistry: false,
        ..Default::default()
    };
    let records: Vec<_> =
        SdfValidator::new(std::io::Cursor::new(BAD_VALENCE.as_bytes()), options).collect();
    assert_eq!(records[0].status, SdfRecordStatus::Accepted);
}

#[test]
fn resumes_from_a_checkpoint() {
    let input = format!("{GOOD}{MALFORMED}{BAD_VALENCE}{GOOD}\n");
    let all = run(&input);
    let mut validator = SdfValidator::new(
        std::io::Cursor::new(input.as_bytes()),
        SdfValidateOptions::default(),
    );
    let first = validator.next().unwrap();
    let second = validator.next().unwrap();
    assert_eq!((first.index, second.index), (0, 1));
    let checkpoint = validator.checkpoint();
    assert_eq!(checkpoint.next_index, 2);
    let mut reader = std::io::Cursor::new(input.as_bytes());
    skip_decoded_bytes(&mut reader, checkpoint.byte_offset).unwrap();
    let rest: Vec<_> =
        SdfValidator::resume(reader, SdfValidateOptions::default(), checkpoint).collect();
    assert_eq!(rest.len(), 2);
    for (a, b) in rest.iter().zip(&all[2..]) {
        assert_eq!(a.index, b.index);
        assert_eq!(a.byte_offset, b.byte_offset);
        assert_eq!(a.first_line, b.first_line);
        assert_eq!(a.raw, b.raw);
        assert_eq!(a.status, b.status);
    }
}

#[test]
fn summary_counts() {
    let input = format!("{GOOD}{MALFORMED}{BAD_VALENCE}{BAD_KEKULE}");
    let mut summary = SdfValidationSummary::default();
    for r in run(&input) {
        summary.add(&r);
    }
    assert_eq!(summary.records, 4);
    assert_eq!(summary.accepted, 1);
    assert_eq!(summary.rejected, 3);
    assert_eq!(summary.rejected_by_code["malformed_record"], 1);
    assert_eq!(summary.bytes, input.len() as u64);
}

#[test]
fn gzip_input() {
    use std::io::Write;
    let input = format!("{GOOD}{MALFORMED}");
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    enc.write_all(input.as_bytes()).unwrap();
    let gz = enc.finish().unwrap();
    let decoded =
        crate::SdfInput::new(std::io::Cursor::new(gz), crate::SdfCompression::Auto).unwrap();
    let records: Vec<_> = SdfValidator::new(decoded, SdfValidateOptions::default()).collect();
    assert_eq!(records.len(), 2);
    assert_eq!(records[1].status, SdfRecordStatus::Rejected);
}

#[test]
fn parse_errors_map_to_codes_and_absolute_lines() {
    let s = String::new;
    let cases = [
        (
            MolParseError::ResourceLimit {
                resource: "atoms",
                actual: 2,
                limit: 1,
            },
            "resource_limit",
            Some("parser_limit"),
            None,
        ),
        (
            MolParseError::InvalidHeader {
                line: 2,
                detail: s(),
            },
            "malformed_record",
            Some("invalid_header"),
            Some(11),
        ),
        (
            MolParseError::InvalidCountLine {
                line: 4,
                detail: s(),
            },
            "malformed_record",
            Some("invalid_counts_line"),
            Some(13),
        ),
        (
            MolParseError::InvalidAtomLine {
                line: 5,
                detail: s(),
            },
            "malformed_record",
            Some("invalid_atom_line"),
            Some(14),
        ),
        (
            MolParseError::InvalidBondLine {
                line: 6,
                detail: s(),
            },
            "malformed_record",
            Some("invalid_bond_line"),
            Some(15),
        ),
        (
            MolParseError::InvalidPropertyLine {
                line: 7,
                detail: s(),
            },
            "malformed_record",
            Some("invalid_property_line"),
            Some(16),
        ),
        (
            MolParseError::UnknownElement {
                symbol: "Xx".into(),
                line: 5,
            },
            "malformed_record",
            Some("unknown_element"),
            Some(14),
        ),
        (
            MolParseError::UnexpectedEnd,
            "malformed_record",
            Some("unexpected_end"),
            None,
        ),
        (
            MolParseError::V3000ParseError { line: 8, msg: s() },
            "malformed_record",
            Some("v3000"),
            Some(17),
        ),
        (
            MolParseError::Io("stream did not contain valid UTF-8".into()),
            "malformed_record",
            Some("invalid_utf8"),
            None,
        ),
        (
            MolParseError::Io("broken pipe".into()),
            "malformed_record",
            Some("io"),
            None,
        ),
    ];
    for (error, code, detail, line) in cases {
        let issue = parse_issue(&error, 10);
        assert_eq!(issue.severity, SdfIssueSeverity::Error);
        assert_eq!(
            (issue.code, issue.detail, issue.line),
            (code, detail, line),
            "{error}"
        );
        assert_eq!(issue.message, error.to_string());
    }
}

#[test]
fn summary_counts_warnings_and_status_names() {
    let input = format!("{GOOD}{}", GOOD.trim_end_matches("$$$$\n"));
    let records = run(&input);
    let mut summary = SdfValidationSummary::default();
    for r in &records {
        summary.add(r);
    }
    assert_eq!(summary.accepted, 1);
    assert_eq!(summary.accepted_with_warnings, 1);
    assert_eq!(summary.warnings_by_code["missing_terminator"], 1);
    assert_eq!(SdfRecordStatus::Accepted.as_str(), "accepted");
    assert_eq!(
        SdfRecordStatus::AcceptedWithWarnings.as_str(),
        "accepted_with_warnings"
    );
    assert_eq!(SdfRecordStatus::Rejected.as_str(), "rejected");
    assert!(SdfRecordStatus::AcceptedWithWarnings.is_accepted());
    assert!(!SdfRecordStatus::Rejected.is_accepted());
    assert_eq!(SdfIssueSeverity::Warning.as_str(), "warning");
    assert_eq!(SdfIssueSeverity::Error.as_str(), "error");
}

struct FailAfter<'a> {
    data: &'a [u8],
}

impl std::io::Read for FailAfter<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.data.is_empty() {
            return Err(std::io::Error::other("disk gone"));
        }
        let n = buf.len().min(self.data.len());
        buf[..n].copy_from_slice(&self.data[..n]);
        self.data = &self.data[n..];
        Ok(n)
    }
}

#[test]
fn io_error_ends_the_stream_and_is_reported() {
    let reader = std::io::BufReader::new(FailAfter {
        data: GOOD.as_bytes(),
    });
    let mut validator = SdfValidator::new(reader, SdfValidateOptions::default());
    let records: Vec<_> = validator.by_ref().collect();
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].status, SdfRecordStatus::Accepted);
    assert_eq!(validator.io_error().unwrap().to_string(), "disk gone");
}

#[test]
fn skipping_past_the_end_is_an_error() {
    let mut reader = std::io::Cursor::new(b"abc".to_vec());
    let error = skip_decoded_bytes(&mut reader, 10).unwrap_err();
    assert_eq!(error.kind(), std::io::ErrorKind::UnexpectedEof);
}

#[test]
fn trailing_blank_text_is_kept() {
    let input = format!("{GOOD}\n \n");
    let records = run(&input);
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].raw, input.as_bytes());
    assert_eq!(records[0].first_line, 1);
    let only_blank = run("\n \n");
    assert!(only_blank.is_empty());
}

#[test]
fn kept_records_and_empty_structures() {
    let empty = "empty
  test

  0  0  0  0  0  0  0  0  0  0999 V2000
M  END
$$$$
";
    let options = SdfValidateOptions {
        keep_records: true,
        ..Default::default()
    };
    let records: Vec<_> = SdfValidator::new(
        std::io::Cursor::new(format!("{GOOD}{empty}").into_bytes()),
        options,
    )
    .collect();
    assert_eq!(records[0].record.as_ref().unwrap().mol.atom_count(), 3);
    assert_eq!(records[1].issues[0].code, "empty_structure");
    assert_eq!(records[1].status, SdfRecordStatus::AcceptedWithWarnings);
}

#[test]
fn stereo_and_geometry_problems_are_warnings() {
    // Wedge on a centre with overlapping flat neighbours.
    let wedge = format!(
        "{}$$$$\n",
        include_str!("../../tests/fixtures/sdf_overlapping_flat_neighbors_v2000.mol")
    );
    // Declared 3D, but every z is zero.
    let flat_3d = GOOD.replacen("  test\n", "  chematic          3D\n", 1);
    // A double bond drawn with every atom on one line has no E/Z direction.
    let collinear = "but2ene
  test

  4  3  0  0  0  0  0  0  0  0999 V2000
   -1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  0
  3  4  1  0
M  END
$$$$
";
    let records = run(&format!("{wedge}{flat_3d}{collinear}"));
    let codes: Vec<Vec<&str>> = records
        .iter()
        .map(|r| r.issues.iter().map(|i| i.code).collect())
        .collect();
    assert!(codes[0].contains(&"stereo_wedge_rejected"), "{codes:?}");
    assert!(codes[1].contains(&"geometry_mismatch"), "{codes:?}");
    for r in &records {
        assert!(r.status.is_accepted(), "{codes:?}");
    }
    let mut summary = SdfValidationSummary::default();
    for r in &records {
        summary.add(r);
    }
    assert!(
        summary
            .warnings_by_code
            .contains_key("stereo_wedge_rejected")
    );
    assert!(codes[2].contains(&"ez_bond_rejected"), "{codes:?}");
}

#[test]
fn checkpoint_between_records() {
    let input = format!("{GOOD}{GOOD}");
    let mut validator = SdfValidator::new(
        std::io::Cursor::new(input.as_bytes()),
        SdfValidateOptions::default(),
    );
    assert_eq!(
        validator.checkpoint(),
        SdfCheckpoint {
            next_index: 0,
            byte_offset: 0,
            line: 1
        }
    );
    let records: Vec<_> = validator.by_ref().collect();
    assert_eq!(records.len(), 2);
    let end = validator.checkpoint();
    assert_eq!(end.next_index, 2);
    assert_eq!(end.byte_offset, input.len() as u64);
}

#[test]
fn query_bond_outside_the_rdkit_model_is_unsupported() {
    // Bond type 8 ("any") has no SMILES-model bond order.
    let any_bond = GOOD.replacen("  1  2  1  0\n", "  1  2  8  0\n", 1);
    let records = run(&any_bond);
    let codes: Vec<&str> = records[0].issues.iter().map(|i| i.code).collect();
    assert_eq!(codes, ["unsupported_feature"], "{codes:?}");
    assert_eq!(records[0].status, SdfRecordStatus::Rejected);
}

#[test]
fn either_double_bonds_are_not_warned_about() {
    let input = "but-2-ene
  test

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  2  3
  3  4  1  0
M  END
$$$$
";
    let records = run(input);
    assert_eq!(records.len(), 1);
    assert!(
        records[0]
            .issues
            .iter()
            .all(|i| i.code != "ez_bond_rejected"),
        "{:?}",
        records[0].issues
    );
}
