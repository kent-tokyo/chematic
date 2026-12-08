use chematic_trajectory::{
    Frame,
    trr::{TrrError, TrrFrame, TrrReader},
    trr_write::{Precision, TrrWriter},
};

fn common() -> Frame {
    Frame {
        positions: vec![[1., 2., 3.], [4., 5., 6.]],
        velocities: Some(vec![[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]]),
        forces: Some(vec![[1.2, -0.3, 0.], [0.4, 0.5, 0.6]]),
        cell: Some([[10., 0., 0.], [1., 11., 0.], [0., 0., 12.]]),
        time_ps: Some(1.25),
        step: Some(42),
    }
}

#[test]
fn common_to_trr_roundtrip_keeps_units_and_explicit_metadata() {
    let input = common();
    let frame = TrrFrame::from_frame(&input, 0.25).unwrap();
    assert_eq!(frame.step, 42);
    assert_eq!(frame.time_ps, 1.25);
    assert_eq!(frame.lambda, 0.25);
    assert!(frame.virial.is_none() && frame.pressure.is_none());
    assert!((frame.forces.as_ref().unwrap()[0][0] - 12.).abs() < 1e-12);
    let mut writer = TrrWriter::new(Vec::new(), Precision::Double, 10, 1, 4096, 4096);
    writer.write_frame(&frame).unwrap();
    let data = writer.into_inner();
    if let Ok(path) = std::env::var("CHEMATIC_TRR_FROM_FRAME_EXPORT") {
        std::fs::write(path, &data).unwrap();
    }
    let decoded = TrrReader::new(&data[..], data.len() as u64, 10, 1)
        .next()
        .unwrap()
        .unwrap();
    let output = decoded.to_frame().unwrap();
    for (actual, expected) in output
        .positions
        .iter()
        .flatten()
        .zip(input.positions.iter().flatten())
    {
        assert!((actual - expected).abs() < 1e-12);
    }
    for (actual, expected) in output
        .velocities
        .unwrap()
        .iter()
        .flatten()
        .zip(input.velocities.unwrap().iter().flatten())
    {
        assert!((actual - expected).abs() < 1e-12);
    }
    for (actual, expected) in output
        .forces
        .unwrap()
        .iter()
        .flatten()
        .zip(input.forces.unwrap().iter().flatten())
    {
        assert!((actual - expected).abs() < 1e-12);
    }
    assert_eq!(output.step, Some(42));
    assert_eq!(output.time_ps, Some(1.25));
}

#[test]
fn common_to_trr_rejects_missing_or_unrepresentable_data() {
    let mut value = common();
    value.step = None;
    assert!(matches!(
        TrrFrame::from_frame(&value, 0.),
        Err(TrrError::Invalid(_))
    ));
    value.step = Some(i64::MAX);
    assert!(TrrFrame::from_frame(&value, 0.).is_err());
    value.step = Some(42);
    value.time_ps = None;
    assert!(TrrFrame::from_frame(&value, 0.).is_err());
    value.time_ps = Some(1.25);
    assert!(TrrFrame::from_frame(&value, f64::NAN).is_err());
    value.velocities = Some(vec![[0.; 3]]);
    assert!(TrrFrame::from_frame(&value, 0.).is_err());
    value.velocities = None;
    value.forces.as_mut().unwrap()[0][0] = f64::MAX;
    assert!(TrrFrame::from_frame(&value, 0.).is_err());
    assert_eq!(value.positions, common().positions);
}

#[test]
fn common_to_trr_preserves_absence_and_rejects_nonfinite_values() {
    let mut value = common();
    value.velocities = None;
    value.forces = None;
    value.cell = None;
    let raw = TrrFrame::from_frame(&value, 0.).unwrap();
    let restored = raw.to_frame().unwrap();
    assert!(restored.velocities.is_none());
    assert!(restored.forces.is_none());
    assert!(restored.cell.is_none());
    value.positions[0][0] = f64::NAN;
    assert!(TrrFrame::from_frame(&value, 0.).is_err());
    value = common();
    value.cell.as_mut().unwrap()[0][0] = f64::INFINITY;
    assert!(TrrFrame::from_frame(&value, 0.).is_err());
    value = common();
    value.positions.clear();
    assert!(TrrFrame::from_frame(&value, 0.).is_err());
}
