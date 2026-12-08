use chematic_mol::delphi_phi::{PhiError, parse_delphi_phi};

#[test]
fn reads_gfortran_little_and_big_endian_records() {
    for data in [
        &include_bytes!("fixtures/delphi_phi/le.phi")[..],
        &include_bytes!("fixtures/delphi_phi/be.phi")[..],
    ] {
        let doc = parse_delphi_phi(data, 1024, 27).unwrap();
        assert_eq!(doc.grid.shape, [3, 3, 3]);
        assert_eq!(doc.grid.origin, [9.5, 19.5, 29.5]);
        assert_eq!(doc.grid.axes, [[0.5, 0., 0.], [0., 0.5, 0.], [0., 0., 0.5]]);
        assert_eq!(doc.center, [10., 20., 30.]);
        assert_eq!(doc.scale, 2.);
        for x in 0..3 {
            for y in 0..3 {
                for z in 0..3 {
                    assert_eq!(
                        doc.grid.get(x, y, z).unwrap(),
                        (100 * (x + 1) + 10 * (y + 1) + (z + 1)) as f64
                    );
                }
            }
        }
        assert!(doc.title.starts_with(b"Fortran independent fixture"));
    }
}
#[test]
fn refuses_truncation_corruption_and_limits() {
    let data = include_bytes!("fixtures/delphi_phi/le.phi");
    for end in 0..data.len() {
        assert!(
            parse_delphi_phi(&data[..end], 1024, 27).is_err(),
            "cut {end}"
        );
    }
    assert!(matches!(
        parse_delphi_phi(data, 1024, 26),
        Err(PhiError::Limit)
    ));
    assert!(matches!(
        parse_delphi_phi(data, 10, 27),
        Err(PhiError::Limit)
    ));
    let mut bad = data.to_vec();
    bad[24..28].copy_from_slice(&19i32.to_le_bytes());
    assert!(matches!(
        parse_delphi_phi(&bad, 1024, 27),
        Err(PhiError::Invalid("record marker"))
    ));
    let mut bad = data.to_vec();
    bad[250..254].copy_from_slice(&0f32.to_le_bytes());
    assert!(matches!(
        parse_delphi_phi(&bad, 1024, 27),
        Err(PhiError::Invalid("scale or center"))
    ));
    let mut bad = data.to_vec();
    bad[110..114].copy_from_slice(&f32::NAN.to_le_bytes());
    assert!(matches!(
        parse_delphi_phi(&bad, 1024, 27),
        Err(PhiError::Invalid("nonfinite data"))
    ));
    let mut bad = data.to_vec();
    bad.push(0);
    assert!(matches!(
        parse_delphi_phi(&bad, 1024, 27),
        Err(PhiError::Invalid("metadata or trailing bytes"))
    ));
}

#[test]
fn single_byte_corruption_never_panics_and_errors_display() {
    for data in [
        &include_bytes!("fixtures/delphi_phi/le.phi")[..],
        &include_bytes!("fixtures/delphi_phi/be.phi")[..],
    ] {
        for at in 0..data.len() {
            for mask in [0x01u8, 0x10, 0x80, 0xff] {
                let mut bad = data.to_vec();
                bad[at] ^= mask;
                if let Err(e) = parse_delphi_phi(&bad, 1024, 27) {
                    assert!(!e.to_string().is_empty());
                }
            }
        }
    }
    for e in [PhiError::Truncated, PhiError::Invalid("x"), PhiError::Limit] {
        assert!(!e.to_string().is_empty());
    }
}
