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
