use chematic_trajectory::trr::TrrReader;

#[test]
fn mdanalysis_fixture_matches_positions_and_time() {
    let bytes = include_bytes!("fixtures/mda-3frames.trr");
    let oracle: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/mda-3frames.json")).unwrap();
    let frames: Vec<_> = TrrReader::new(&bytes[..], bytes.len() as u64, 100, 3)
        .map(Result::unwrap)
        .collect();
    let expected = oracle["trr"].as_array().unwrap();
    assert_eq!(frames.len(), expected.len());
    for (frame, expected) in frames.iter().zip(expected) {
        assert!((frame.time_ps - expected["time_ps"].as_f64().unwrap()).abs() < 1e-6);
        let positions = frame.positions.as_ref().unwrap();
        let expected_positions = expected["positions"].as_array().unwrap();
        assert_eq!(positions.len(), expected_positions.len());
        for (pos, exp) in positions.iter().zip(expected_positions) {
            for i in 0..3 {
                assert!((pos[i] - exp[i].as_f64().unwrap()).abs() < 1e-5);
            }
        }
    }
}

#[test]
fn truncated_frame_is_not_clean_eof() {
    let data = include_bytes!("fixtures/mda-3frames.trr");
    let mut reader = TrrReader::new(&data[..data.len() - 1], 4096, 100, 10);
    assert!(reader.next().unwrap().is_ok());
    assert!(reader.next().unwrap().is_ok());
    assert!(reader.next().unwrap().is_err());
    assert!(reader.next().is_none());
}

fn double_frame() -> Vec<u8> {
    let mut out = Vec::new();
    let int = |out: &mut Vec<u8>, n: i32| out.extend(n.to_be_bytes());
    int(&mut out, 1993);
    int(&mut out, 13);
    int(&mut out, 12);
    out.extend(b"GMX_trn_file");
    for size in [0, 0, 72, 0, 0, 0, 0, 24, 24, 24, 1, 5, 0] {
        int(&mut out, size);
    }
    for value in [
        2.5f64, 0.25, 2., 0., 0., 0., 3., 0., 0., 0., 4., 1., 2., 3., 0.1, 0.2, 0.3, 4., 5., 6.,
    ] {
        out.extend(value.to_be_bytes());
    }
    out
}

#[test]
fn double_precision_coordinates_velocities_and_forces() {
    let data = double_frame();
    let mut reader = TrrReader::new(&data[..], data.len() as u64, 1, 1);
    let frame = reader.next().unwrap().unwrap();
    assert_eq!(frame.positions.as_ref().unwrap()[0], [10., 20., 30.]);
    assert_eq!(frame.velocities.as_ref().unwrap()[0], [1., 2., 3.]);
    assert_eq!(frame.forces.as_ref().unwrap()[0], [4., 5., 6.]);
    assert_eq!(frame.cell.unwrap()[2][2], 40.);
    assert_eq!(frame.time_ps, 2.5);
    let common = frame.to_frame().unwrap();
    assert_eq!(common.step, Some(5));
    let force = common.forces.unwrap()[0];
    for (actual, expected) in force.into_iter().zip([0.4, 0.5, 0.6]) {
        assert!((actual - expected).abs() < 1e-12);
    }
    assert!(reader.next().is_none());
}

#[test]
fn rejects_size_limits_and_malformed_headers() {
    let data = double_frame();
    assert!(TrrReader::new(&data[..], 80, 1, 1).next().unwrap().is_err());
    assert!(
        TrrReader::new(&data[..], 1000, 0, 1)
            .next()
            .unwrap()
            .is_err()
    );
    let mut wrong = data.clone();
    wrong[32..36].copy_from_slice(&73i32.to_be_bytes());
    assert!(
        TrrReader::new(&wrong[..], 1000, 2, 1)
            .next()
            .unwrap()
            .is_err()
    );
    let mut wrong = data;
    wrong[0] = 0xff;
    assert!(
        TrrReader::new(&wrong[..], 1000, 2, 1)
            .next()
            .unwrap()
            .is_err()
    );
}

#[test]
fn common_frame_preserves_optional_force_semantics() {
    let data = double_frame();
    let mut reader = TrrReader::new(&data[..], data.len() as u64, 1, 1);
    let mut raw = reader.next().unwrap().unwrap();
    raw.forces = None;
    assert!(raw.to_frame().unwrap().forces.is_none());
    raw.positions = None;
    assert!(raw.to_frame().is_none());
}

#[test]
fn reports_precision_per_frame_and_preserves_it_when_switching_writer() {
    use chematic_trajectory::trr::TrrFrame;
    use chematic_trajectory::trr_write::{Precision, TrrWriter};
    let mut frame = TrrFrame {
        positions: Some(vec![[1.0, 2.0, 3.0]]),
        velocities: Some(vec![[0.1, 0.2, 0.3]]),
        forces: Some(vec![[4.0, 5.0, 6.0]]),
        cell: None,
        virial: Some([[1.25; 3]; 3]),
        pressure: None,
        step: 42,
        time_ps: 3.5,
        lambda: 0.25,
    };
    let mut writer = TrrWriter::new(Vec::new(), Precision::Single, 10, 3, 100_000, 100_000);
    writer.write_frame(&frame).unwrap();
    writer.set_precision(Precision::Double);
    frame.pressure = Some([[2.5; 3]; 3]);
    frame.virial = None;
    frame.lambda = 0.625;
    writer.write_frame(&frame).unwrap();
    let bytes = writer.into_inner();
    let mut reader = TrrReader::new(&bytes[..], bytes.len() as u64, 10, 3);
    assert_eq!(reader.last_precision_bytes(), None);
    let first = reader.next().unwrap().unwrap();
    assert_eq!(reader.last_precision_bytes(), Some(4));
    assert_eq!(first.lambda, 0.25);
    assert_eq!(first.virial, Some([[1.25; 3]; 3]));
    let second = reader.next().unwrap().unwrap();
    assert_eq!(reader.last_precision_bytes(), Some(8));
    assert_eq!(second.lambda, 0.625);
    assert_eq!(second.pressure, Some([[2.5; 3]; 3]));
    assert!(reader.next().is_none());
    assert_eq!(reader.last_precision_bytes(), Some(8));
}
