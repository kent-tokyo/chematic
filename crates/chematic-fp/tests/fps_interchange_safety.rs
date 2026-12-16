use chematic_fp::fps::{FpsError, FpsHeader, FpsReader, FpsWriter, parse_fps_document};
use std::io::Cursor;

#[test]
fn rejects_each_metadata_injection_before_writing_any_bytes() {
    let mut headers = Vec::new();
    let mut h = FpsHeader::new(8);
    h.fp_type = Some("type\n01\tinjected".into());
    headers.push(h);
    let mut h = FpsHeader::new(8);
    h.software = Some("tool\r#num_bits=1".into());
    headers.push(h);
    let mut h = FpsHeader::new(8);
    h.source.push("source\n#num_bits=1".into());
    headers.push(h);
    let mut h = FpsHeader::new(8);
    h.comments.push("comment\rrecord".into());
    headers.push(h);
    let mut h = FpsHeader::new(8);
    h.extra.push("custom\n00\tid".into());
    headers.push(h);
    for key in [
        "num_bits=16",
        "type=other",
        "software=other",
        "source=other",
        "comment=other",
    ] {
        let mut h = FpsHeader::new(8);
        h.extra.push(key.into());
        headers.push(h);
    }
    let mut h = FpsHeader::new(8);
    h.extra.extend(["FPS1".into(), "FPS2".into()]);
    headers.push(h);
    for header in headers {
        let mut output = Vec::new();
        let err = match FpsWriter::new(&mut output, &header) {
            Err(e) => e,
            Ok(_) => panic!("invalid header accepted"),
        };
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert!(output.is_empty());
    }
}

#[test]
fn reader_rejects_duplicate_singletons_and_version_lines() {
    for header in [
        "#num_bits=8\n#num_bits=16\n",
        "#num_bits=8\n#type=a\n#type=b\n",
        "#num_bits=8\n#software=a\n#software=b\n",
        "#FPS1\n#FPS2\n#num_bits=8\n",
    ] {
        assert!(
            matches!(
                FpsReader::new(Cursor::new(header)),
                Err(FpsError::Io(ref e)) if e.kind() == std::io::ErrorKind::InvalidData && e.to_string().starts_with("duplicate FPS header")
            ),
            "{header:?}"
        );
    }
    assert!(matches!(
        FpsReader::new(Cursor::new("#num_bits=0\n")),
        Err(FpsError::InvalidNumBits(_))
    ));
    let reader = FpsReader::new(Cursor::new(
        "#FPS1\n#num_bits=8\n#source=a\n#source=b\n#comment=c\n#comment=d\n01\tid\n",
    ))
    .unwrap();
    assert_eq!(reader.header().source, ["a", "b"]);
    assert_eq!(reader.header().comments, ["c", "d"]);
}

#[test]
fn reader_rejects_record_separator_in_identifier_and_stops() {
    for record in ["01\tid\textra\n", "01\tid\r\r\n", "01\tid\r"] {
        let text = format!("#num_bits=8\n{record}02\tvalid\n");
        let mut reader = FpsReader::new(Cursor::new(text)).unwrap();
        assert!(
            matches!(reader.next(), Some(Err(FpsError::MalformedRecord(_)))),
            "{record:?}"
        );
        assert!(reader.next().is_none());
    }
}

#[test]
fn valid_crlf_and_unterminated_records_preserve_identifiers() {
    for text in [
        "#FPS1\r\n#num_bits=8\r\n01\tid\r\n",
        "#FPS1\n#num_bits=8\n01\tid",
    ] {
        let records = FpsReader::new(Cursor::new(text))
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(records[0].id, "id");
        assert_eq!(parse_fps_document(text).unwrap().records[0].id, "id");
    }
}
