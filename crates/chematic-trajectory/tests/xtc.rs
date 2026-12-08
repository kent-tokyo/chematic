use chematic_trajectory::xtc::XtcReader;

fn one_atom_frame() -> Vec<u8> {
    let mut data = Vec::new();
    for v in [1995i32, 1, 17] {
        data.extend(v.to_be_bytes());
    }
    data.extend(1.25f32.to_be_bytes());
    for v in [2f32, 0., 0., 0., 3., 0., 0., 0., 4.] {
        data.extend(v.to_be_bytes());
    }
    data.extend(1i32.to_be_bytes());
    for v in [0.1f32, 0.2, 0.3] {
        data.extend(v.to_be_bytes());
    }
    data
}

#[test]
fn reads_small_uncompressed_frame_and_rejects_truncation() {
    let data = one_atom_frame();
    let frame = XtcReader::new(&data[..], data.len() as u64, 9, 1)
        .next()
        .unwrap()
        .unwrap();
    assert_eq!(frame.step, Some(17));
    assert_eq!(frame.time_ps, Some(1.25));
    assert!((frame.positions[0][0] - 1.).abs() < 1e-6);
    assert_eq!(frame.cell.unwrap()[2][2], 40.);
    assert!(
        XtcReader::new(&data[..data.len() - 1], data.len() as u64, 9, 1)
            .next()
            .unwrap()
            .is_err()
    );
}

#[test]
fn compressed_mdanalysis_frames_match_oracle() {
    let data = include_bytes!("fixtures/mda-20.xtc");
    let oracle: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/xtc-oracle.json")).unwrap();
    let case = oracle["cases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["natoms"] == 20)
        .unwrap();
    let expected = case["frames"].as_array().unwrap();
    let frames: Vec<_> = XtcReader::new(&data[..], data.len() as u64, 20, 4)
        .map(Result::unwrap)
        .collect();
    assert_eq!(frames.len(), expected.len());
    for (frame, exp) in frames.iter().zip(expected) {
        assert_eq!(frame.step, exp["step"].as_i64());
        assert!((frame.time_ps.unwrap() - exp["time_ps"].as_f64().unwrap()).abs() < 1e-4);
        for (actual, wanted) in frame
            .positions
            .iter()
            .zip(exp["coords_angstrom"].as_array().unwrap())
        {
            for j in 0..3 {
                assert!((actual[j] - wanted[j].as_f64().unwrap()).abs() < 0.006);
            }
        }
        assert_eq!(frame.positions.len(), 20);
    }
}

#[test]
fn compression_boundary_fixtures_match_reference() {
    let oracle: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/mda-boundary.json")).unwrap();
    let cases: [(usize, &[u8]); 3] = [
        (9, include_bytes!("fixtures/mda-9.xtc")),
        (10, include_bytes!("fixtures/mda-10.xtc")),
        (11, include_bytes!("fixtures/mda-11.xtc")),
    ];
    for (n, data) in cases {
        let expected = oracle[n.to_string()].as_array().unwrap();
        let frames: Vec<_> = XtcReader::new(data, data.len() as u64, n, 10)
            .map(|r| r.unwrap_or_else(|e| panic!("{n} atoms: {e:?}")))
            .collect();
        assert_eq!(frames.len(), expected.len());
        for (frame, exp) in frames.iter().zip(expected) {
            assert_eq!(frame.positions.len(), n);
            for (actual, wanted) in frame
                .positions
                .iter()
                .zip(exp["positions"].as_array().unwrap())
            {
                for j in 0..3 {
                    assert!(
                        (actual[j] - wanted[j].as_f64().unwrap()).abs() < 0.006,
                        "{n} atoms: {actual:?} vs {wanted}"
                    );
                }
            }
        }
    }
}

#[test]
fn compressed_truncation_and_invalid_metadata_are_errors() {
    let bytes = include_bytes!("fixtures/mda-20.xtc");
    for length in [60, 80, 100, bytes.len() - 1] {
        let results: Vec<_> =
            XtcReader::new(&bytes[..length], bytes.len() as u64, 20, 10).collect();
        assert!(results.last().unwrap().is_err());
    }
    let mut bad = bytes.to_vec();
    bad[56..60].copy_from_slice(&0f32.to_be_bytes());
    assert!(
        XtcReader::new(&bad[..], bad.len() as u64, 20, 10)
            .next()
            .unwrap()
            .is_err()
    );
    let mut bad = bytes.to_vec();
    bad[84..88].copy_from_slice(&(-1i32).to_be_bytes());
    assert!(
        XtcReader::new(&bad[..], bad.len() as u64, 20, 10)
            .next()
            .unwrap()
            .is_err()
    );
}

#[test]
fn every_truncated_prefix_stops_without_panicking() {
    let bytes = include_bytes!("fixtures/mda-20.xtc");
    for n in 1..bytes.len() {
        let mut reader = XtcReader::new(&bytes[..n], bytes.len() as u64, 20, 10);
        while let Some(Ok(_)) = reader.next() {}
        assert!(reader.next().is_none());
    }
}

#[test]
fn precision_metadata_is_per_frame_and_absent_for_raw_coordinates() {
    let raw = one_atom_frame();
    let mut reader = XtcReader::new(&raw[..], raw.len() as u64, 1, 1);
    let frame = reader.next_with_metadata().unwrap().unwrap();
    assert_eq!(frame.precision_per_nm, None);
    assert_eq!(frame.frame.step, Some(17));
    assert!(reader.next_with_metadata().is_none());

    let data = include_bytes!("fixtures/mda-20.xtc");
    let stored = f32::from_be_bytes(data[56..60].try_into().unwrap()) as f64;
    let mut reader = XtcReader::new(&data[..], data.len() as u64, 20, 4);
    let first = reader.next_with_metadata().unwrap().unwrap();
    assert_eq!(first.precision_per_nm, Some(stored));
    assert_eq!(first.frame.positions.len(), 20);
    let second = reader.next().unwrap().unwrap();
    let third = reader.next_with_metadata().unwrap().unwrap();
    assert_eq!(second.positions.len(), 20);
    assert_eq!(third.frame.positions.len(), 20);
    assert!(third.precision_per_nm.unwrap() > 0.);

    // The two valid copies use different header precision on the fifth frame.
    let mut joined = data.to_vec();
    joined.extend_from_slice(data);
    let fifth_precision_offset = data.len() + 56;
    joined[fifth_precision_offset..fifth_precision_offset + 4]
        .copy_from_slice(&500_f32.to_be_bytes());
    let mut reader = XtcReader::new(&joined[..], joined.len() as u64, 20, 8);
    for _ in 0..4 {
        reader.next_with_metadata().unwrap().unwrap();
    }
    assert_eq!(
        reader
            .next_with_metadata()
            .unwrap()
            .unwrap()
            .precision_per_nm,
        Some(500.)
    );
}
