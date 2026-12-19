use chematic_trajectory::dcd::{DcdError, DcdFourDimensionalReader, DcdReader};

#[test]
fn preserves_fourth_component_and_chemfiles_spatial_coordinates() {
    let files: [&[u8]; 3] = [
        include_bytes!("fixtures/chemfiles-4d-dynamic.dcd"),
        include_bytes!("fixtures/chemfiles-4d-dynamic-64-le.dcd"),
        include_bytes!("fixtures/chemfiles-4d-dynamic-64-be.dcd"),
    ];
    let reference: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/chemfiles-4d-dynamic.json")).unwrap();
    for &bytes in &files {
        assert!(matches!(
            DcdReader::new(bytes, bytes.len() as u64, 27, 5),
            Err(DcdError::Unsupported("four-dimensional coordinates"))
        ));
        let frames: Vec<_> = DcdFourDimensionalReader::new(bytes, bytes.len() as u64, 27, 5)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(frames.len(), 5);
        for (index, frame) in frames.iter().enumerate() {
            assert_eq!(frame.spatial.positions.len(), 27);
            assert_eq!(frame.fourth.len(), 27);
            for atom in 0..27 {
                for axis in 0..3 {
                    assert_eq!(
                        frame.spatial.positions[atom][axis],
                        reference["positions"][index][atom][axis].as_f64().unwrap()
                    );
                }
                assert_eq!(
                    frame.fourth[atom],
                    reference["fourth"][index][atom].as_f64().unwrap()
                );
            }
        }
    }
}

#[test]
fn rejects_missing_flag_invalid_values_and_truncation() {
    let bytes = include_bytes!("fixtures/chemfiles-4d-dynamic.dcd");
    let regular = include_bytes!("fixtures/chemfiles-fixed-atoms.dcd");
    assert!(matches!(
        DcdFourDimensionalReader::new(&regular[..], regular.len() as u64, 12, 10),
        Err(DcdError::Invalid("missing fourth coordinate flag"))
    ));
    let mut both = bytes.to_vec();
    both[40..44].copy_from_slice(&1_i32.to_le_bytes());
    assert!(matches!(
        DcdFourDimensionalReader::new(&both[..], both.len() as u64, 27, 5),
        Err(DcdError::Unsupported("four-dimensional fixed atoms"))
    ));
    let mut bad = bytes.to_vec();
    bad[628..632].copy_from_slice(&f32::NAN.to_le_bytes());
    let mut reader = DcdFourDimensionalReader::new(&bad[..], bad.len() as u64, 27, 5).unwrap();
    assert!(matches!(
        reader.next().unwrap(),
        Err(DcdError::Invalid("nonfinite fourth coordinate"))
    ));
    let mut truncated =
        DcdFourDimensionalReader::new(&bytes[..bytes.len() - 1], bytes.len() as u64, 27, 5)
            .unwrap();
    assert!(truncated.by_ref().any(|frame| frame.is_err()));
}

#[test]
fn four_dimensional_reader_reports_header_and_consumed_bytes() {
    let bytes = include_bytes!("fixtures/chemfiles-4d-dynamic.dcd");
    let mut reader = DcdFourDimensionalReader::new(&bytes[..], bytes.len() as u64, 27, 5).unwrap();
    assert_eq!(&reader.header().raw()[..4], b"CORD");
    let before = reader.consumed();
    assert!(before > 0);
    reader.next().unwrap().unwrap();
    assert!(reader.consumed() > before);
    assert!(reader.consumed() <= bytes.len() as u64);
}
