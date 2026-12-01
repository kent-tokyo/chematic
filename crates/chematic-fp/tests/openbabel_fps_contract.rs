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
