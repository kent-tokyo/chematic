use chematic_trajectory::dcd::DcdReader;

#[test]
fn mdanalysis_coordinates_match() {
    let bytes = include_bytes!("fixtures/mda-3frames.dcd");
    let expected: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/mda-3frames.json")).unwrap();
    let frames: Vec<_> = DcdReader::new(&bytes[..], bytes.len() as u64, 100, 3)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    let reference = expected["dcd"].as_array().unwrap();
    assert_eq!(frames.len(), reference.len());
    for (frame, oracle) in frames.iter().zip(reference) {
        for (point, expected) in frame
            .positions
            .iter()
            .zip(oracle["positions"].as_array().unwrap())
        {
            for i in 0..3 {
                assert!((point[i] - expected[i].as_f64().unwrap()).abs() < 1e-5);
            }
        }
        assert_eq!(frame.positions.len(), 12);
        assert!(frame.raw_cell.is_some());
    }
}

#[test]
fn truncated_frame_and_bad_header_are_errors() {
    let bytes = include_bytes!("fixtures/mda-3frames.dcd");
    let mut r = DcdReader::new(&bytes[..bytes.len() - 1], 4096, 100, 3).unwrap();
    assert!(r.next().unwrap().is_ok());
    assert!(r.next().unwrap().is_ok());
    assert!(r.next().unwrap().is_err());
    assert!(r.next().is_none());
    assert!(DcdReader::new(&bytes[..], 4096, 5, 3).is_err());
}

#[test]
fn big_endian_records_and_explicit_cell_convention() {
    use chematic_trajectory::dcd::CellAngles;
    let little = include_bytes!("fixtures/mda-3frames.dcd");
    let mut big = little.to_vec();
    fn swap4(data: &mut [u8], at: usize) {
        data[at..at + 4].reverse();
    }
    swap4(&mut big, 0);
    for offset in (8..88).step_by(4) {
        swap4(&mut big, offset);
    }
    swap4(&mut big, 88);
    let title_size = i32::from_le_bytes(little[92..96].try_into().unwrap()) as usize;
    swap4(&mut big, 92);
    swap4(&mut big, 96);
    let mut pos = 96 + title_size;
    for _ in 0..4 {
        swap4(&mut big, pos);
        pos += 4;
    }
    for _ in 0..3 {
        swap4(&mut big, pos);
        pos += 4;
        for _ in 0..6 {
            big[pos..pos + 8].reverse();
            pos += 8;
        }
        swap4(&mut big, pos);
        pos += 4;
        for _ in 0..3 {
            swap4(&mut big, pos);
            pos += 4;
            for _ in 0..12 {
                swap4(&mut big, pos);
                pos += 4;
            }
            swap4(&mut big, pos);
            pos += 4;
        }
    }
    assert_eq!(pos, little.len());
    let big_reader = DcdReader::new(&big[..], big.len() as u64, 100, 3).unwrap();
    assert_eq!(
        big_reader.header().byte_order(),
        chematic_trajectory::dcd::DcdByteOrder::Big
    );
    assert_eq!(big_reader.header().first_step(), 0);
    assert_eq!(big_reader.header().step_interval(), 1);
    assert_eq!(big_reader.header().raw(), &big[4..88]);
    let delta = f32::from_be_bytes(big_reader.header().raw()[40..44].try_into().unwrap());
    assert!((delta - 20.45483).abs() < 1e-5);
    let lhs: Vec<_> = DcdReader::new(&little[..], little.len() as u64, 100, 3)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    let rhs: Vec<_> = DcdReader::new(&big[..], big.len() as u64, 100, 3)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    for (a, b) in lhs.iter().zip(&rhs) {
        assert_eq!(a.positions, b.positions);
        assert_eq!(a.raw_cell, b.raw_cell);
    }
    let cell = lhs[0].cell_matrix(CellAngles::Cosines).unwrap().unwrap();
    assert!((cell[0][0] - 30.).abs() < 1e-8);
    assert!((cell[1][1] - 32.).abs() < 1e-8);
    assert!((cell[2][2] - 35.).abs() < 1e-8);
    assert!(lhs[0].cell_matrix(CellAngles::Degrees).is_err());
}

#[test]
fn retains_dcd_control_record_without_inferring_time_units() {
    use chematic_trajectory::dcd::DcdByteOrder;
    let mut bytes = include_bytes!("fixtures/mda-3frames.dcd").to_vec();
    bytes[12..16].copy_from_slice(&3_i32.to_le_bytes());
    bytes[16..20].copy_from_slice(&2_i32.to_le_bytes());
    let reader = DcdReader::new(&bytes[..], bytes.len() as u64, 100, 3).unwrap();
    let header = reader.header();
    assert_eq!(header.byte_order(), DcdByteOrder::Little);
    assert_eq!(header.first_step(), 3);
    assert_eq!(header.step_interval(), 2);
    assert_eq!(header.raw(), &bytes[4..88]);
    let timestep = f32::from_le_bytes(header.raw()[40..44].try_into().unwrap());
    assert!((timestep - 20.45483).abs() < 1e-5);
}
