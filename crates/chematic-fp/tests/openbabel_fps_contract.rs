use std::io::Cursor;

use chematic_fp::{FpsReader, FpsWriter};

#[test]
fn open_babel_fp2_records_survive_rust_fps_roundtrip() {
    let source = include_str!("data/openbabel-fp2.fps");
    let reader = FpsReader::new(Cursor::new(source)).unwrap();
    assert_eq!(reader.header().num_bits, 1021);
    assert_eq!(reader.header().fp_type.as_deref(), Some("OpenBabel-FP2/1"));
    assert_eq!(reader.header().software.as_deref(), Some("OpenBabel/3.2.1"));
    let header = reader.header().clone();
    let records = reader.collect::<Result<Vec<_>, _>>().unwrap();
    assert_eq!(
        records.iter().map(|r| r.id.as_str()).collect::<Vec<_>>(),
        ["ethanol", "ethane"]
    );
    let mut output = Vec::new();
    {
        let mut writer = FpsWriter::new(&mut output, &header).unwrap();
        for record in &records {
            writer
                .write_record(&record.id, &record.fingerprint)
                .unwrap();
        }
    }
    let written = String::from_utf8(output).unwrap();
    let source_records: Vec<_> = source
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect();
    let written_records: Vec<_> = written
        .lines()
        .filter(|line| !line.starts_with('#'))
        .collect();
    assert_eq!(written_records, source_records);
    let reader = FpsReader::new(Cursor::new(written)).unwrap();
    assert_eq!(reader.header(), &header);
    assert_eq!(reader.collect::<Result<Vec<_>, _>>().unwrap(), records);
}

#[test]
fn writer_rejects_width_mismatch_without_emitting_a_record() {
    use chematic_fp::{FpsHeader, bitvec::BitVecN};
    let mut output = Vec::new();
    assert!(FpsWriter::new(&mut output, &FpsHeader::new(0)).is_err());
    assert!(output.is_empty());
    {
        let mut writer = FpsWriter::new(&mut output, &FpsHeader::new(8)).unwrap();
        let error = writer.write_record("bad", &BitVecN::new(9)).unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::InvalidInput);
        writer.write_record("good", &BitVecN::new(8)).unwrap();
    }
    let text = String::from_utf8(output).unwrap();
    assert!(!text.contains("bad"));
    let records = FpsReader::new(Cursor::new(text))
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].id, "good");
}

#[test]
fn editable_document_validates_and_roundtrips_open_babel_data() {
    use chematic_fp::{parse_fps_document, write_fps_document};
    let source = include_str!("data/openbabel-fp2.fps");
    let mut doc = parse_fps_document(source).unwrap();
    assert_eq!(doc.header.num_bits, 1021);
    assert_eq!(doc.records.len(), 2);
    assert_eq!(doc.records[0].id, "ethanol");
    doc.records[0].id = "edited".into();
    let output = write_fps_document(&doc).unwrap();
    assert_eq!(parse_fps_document(&output).unwrap(), doc);
    assert!(parse_fps_document("#FPS1\n#num_bits=9\n00fe\tx\n").is_err());
    assert!(parse_fps_document("#FPS1\n#num_bits=8\n#num_bits=16\n0000\tx\n").is_err());
    assert!(parse_fps_document("#num_bits=9999999999999999\n").is_err());
    assert!(parse_fps_document("#num_bits=8\n00\tx\textra\n").is_err());
    let mut bad = doc.clone();
    bad.records[0].hex = "00".into();
    assert!(write_fps_document(&bad).is_err());
    let mut bad = doc.clone();
    bad.header.comments.push("safe\n#num_bits=8".into());
    assert!(write_fps_document(&bad).is_err());
    let mut bad = doc.clone();
    bad.header.extra.push("num_bits=8".into());
    assert!(write_fps_document(&bad).is_err());
    let mut bad = doc;
    bad.records[0].id = "bad\tname".into();
    assert!(write_fps_document(&bad).is_err());
}
