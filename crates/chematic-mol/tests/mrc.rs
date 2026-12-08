use chematic_mol::mrc::{MrcError, OriginPolicy, parse_mrc};

#[test]
fn independent_mrcfile_data_types_and_axis_order() {
    let files: [&[u8]; 7] = [
        include_bytes!("fixtures/mrc/i1.mrc"),
        include_bytes!("fixtures/mrc/le-i2.mrc"),
        include_bytes!("fixtures/mrc/le-u2.mrc"),
        include_bytes!("fixtures/mrc/le-f4.mrc"),
        include_bytes!("fixtures/mrc/be-i2.mrc"),
        include_bytes!("fixtures/mrc/be-u2.mrc"),
        include_bytes!("fixtures/mrc/be-f4.mrc"),
    ];
    for file in files {
        let doc = parse_mrc(file, OriginPolicy::HeaderOrigin, 4096, 100).unwrap();
        assert_eq!(doc.grid.shape, [2, 3, 4]);
        assert_eq!(doc.grid.origin, [10., 20., 30.]);
        for s in 0..4 {
            for r in 0..3 {
                for c in 0..2 {
                    assert_eq!(doc.grid.get(c, r, s).unwrap(), (s * 6 + r * 2 + c) as f64);
                }
            }
        }
        assert!((doc.grid.axes[0][2] - 4.).abs() < 1e-10);
        assert!((doc.grid.axes[1][0] - 2.).abs() < 1e-10);
        assert!((doc.grid.axes[2][1] - 3.).abs() < 1e-10);
        let start = parse_mrc(file, OriginPolicy::StartIndices, 4096, 100)
            .unwrap()
            .grid
            .origin;
        for (actual, expected) in start.into_iter().zip([4., 9., 4.]) {
            assert!((actual - expected).abs() < 1e-10);
        }
    }
}

#[test]
fn rejects_truncation_unsupported_and_limits() {
    let bytes = include_bytes!("fixtures/mrc/le-f4.mrc");
    assert!(matches!(
        parse_mrc(&bytes[..1023], OriginPolicy::HeaderOrigin, 4096, 100),
        Err(MrcError::Truncated)
    ));
    assert!(matches!(
        parse_mrc(bytes, OriginPolicy::HeaderOrigin, 4096, 23),
        Err(MrcError::Limit)
    ));
    let mut bad = bytes.to_vec();
    bad[12..16].copy_from_slice(&4i32.to_le_bytes());
    assert!(matches!(
        parse_mrc(&bad, OriginPolicy::HeaderOrigin, 4096, 100),
        Err(MrcError::Unsupported("mode"))
    ));
    let mut bad = bytes.to_vec();
    bad[64..68].copy_from_slice(&1i32.to_le_bytes());
    assert!(matches!(
        parse_mrc(&bad, OriginPolicy::HeaderOrigin, 4096, 100),
        Err(MrcError::Invalid("axis mapping"))
    ));
}

#[test]
fn preserves_extended_header_and_nonorthogonal_cell() {
    let mut bytes = include_bytes!("fixtures/mrc/le-f4.mrc").to_vec();
    bytes[92..96].copy_from_slice(&4i32.to_le_bytes());
    bytes[60..64].copy_from_slice(&60f32.to_le_bytes());
    bytes.splice(1024..1024, [1, 2, 3, 4]);
    let doc = parse_mrc(&bytes, OriginPolicy::StartIndices, 4096, 100).unwrap();
    assert_eq!(doc.extended_header, [1, 2, 3, 4]);
    assert_eq!(doc.header[92], 4);
    assert!((doc.grid.axes[2][0] - 1.5).abs() < 1e-10);
    assert!((doc.grid.axes[2][1] - 3. * (60f64.to_radians().sin())).abs() < 1e-10);
    assert!((doc.grid.origin[0] - 8.5).abs() < 1e-10);
}

#[test]
fn rejects_nonfinite_values_trailing_bytes_and_negative_extended_header() {
    let bytes = include_bytes!("fixtures/mrc/le-f4.mrc");
    let mut bad = bytes.to_vec();
    bad[1024..1028].copy_from_slice(&f32::NAN.to_le_bytes());
    assert!(matches!(
        parse_mrc(&bad, OriginPolicy::HeaderOrigin, 4096, 100),
        Err(MrcError::Invalid("nonfinite data"))
    ));
    let mut bad = bytes.to_vec();
    bad.push(0);
    assert!(matches!(
        parse_mrc(&bad, OriginPolicy::HeaderOrigin, 4096, 100),
        Err(MrcError::Invalid("trailing bytes"))
    ));
    let mut bad = bytes.to_vec();
    bad[92..96].copy_from_slice(&(-1i32).to_le_bytes());
    assert!(matches!(
        parse_mrc(&bad, OriginPolicy::HeaderOrigin, 4096, 100),
        Err(MrcError::Invalid("extended header length"))
    ));
}
