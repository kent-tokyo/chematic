use chematic_mol::{ExtxyzWriter, XyzProperty, XyzPropertyKind, XyzValue, parse_extxyz};

#[test]
fn invalid_header_metadata_does_not_write_a_partial_frame() {
    let base = parse_extxyz("1\n\nC 0 0 0\n").unwrap();
    let mut cases = Vec::new();
    let mut bad_key = base.clone();
    bad_key.info.push(("bad key".into(), "value".into()));
    cases.push(bad_key);
    let mut bad_value = base.clone();
    bad_value.info.push(("note".into(), "control\u{1}".into()));
    cases.push(bad_value);
    let mut bad_property = base;
    bad_property.properties.push(XyzProperty {
        name: "bad name".into(),
        kind: XyzPropertyKind::Real,
        count: 1,
        values: vec![vec![XyzValue::Real(1.0)]],
    });
    cases.push(bad_property);

    for frame in cases {
        let mut output = Vec::new();
        let error = ExtxyzWriter::new(&mut output)
            .write_frame(&frame)
            .unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
        assert!(output.is_empty());
    }
}

#[test]
fn bracketed_and_control_names_are_refused_before_writing() {
    let base = parse_extxyz("1\n\nC 0 0 0\n").unwrap();
    let mut frames = Vec::new();
    for key in ["k[1]", "k\u{1}"] {
        let mut frame = base.clone();
        frame.info.push((key.into(), "value".into()));
        frames.push((frame, "info key"));
    }
    for name in ["q[1]", "q{x}", "q\u{1}"] {
        let mut frame = base.clone();
        frame.properties.push(XyzProperty {
            name: name.into(),
            kind: XyzPropertyKind::Real,
            count: 1,
            values: vec![vec![XyzValue::Real(1.0)]],
        });
        frames.push((frame, "property name"));
    }
    for (frame, field) in frames {
        let mut output = Vec::new();
        let error = ExtxyzWriter::new(&mut output)
            .write_frame(&frame)
            .unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
        assert!(error.to_string().contains(field), "{error}");
        assert!(output.is_empty());
    }
}
