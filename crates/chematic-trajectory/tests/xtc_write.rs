use chematic_trajectory::{
    Frame,
    xtc::XtcReader,
    xtc_write::{XtcWriteError, XtcWriteOptions, XtcWriter},
};

fn options() -> XtcWriteOptions {
    XtcWriteOptions {
        precision: 1000.,
        max_atoms: 100,
        max_frames: 3,
        max_frame_bytes: 10000,
        max_total_bytes: 30000,
    }
}
fn frame(n: usize, wide: bool) -> Frame {
    let positions = (0..n)
        .map(|i| {
            [
                (i as f64) * 0.137 - 0.2,
                (i as f64) * (-0.213) + 0.1,
                if wide && i == n - 1 {
                    200_000.
                } else {
                    (i as f64) * 0.019
                },
            ]
        })
        .collect();
    Frame {
        positions,
        velocities: None,
        forces: None,
        cell: Some([[20., 0., 0.], [2., 21., 0.], [0., 0., 22.]]),
        time_ps: Some(1.25),
        step: Some(42),
    }
}
#[test]
fn writes_raw_packed_and_large_ranges() {
    for (n, wide, label) in [
        (2, false, "small"),
        (10, false, "ten"),
        (50, false, "fifty"),
        (12, true, "wide"),
    ] {
        let original = frame(n, wide);
        let mut writer = XtcWriter::new(Vec::new(), options()).unwrap();
        writer.write_frame(&original).unwrap();
        writer.write_frame(&original).unwrap();
        let bytes = writer.into_inner();
        if let Ok(prefix) = std::env::var("CHEMATIC_XTC_EXPORT") {
            std::fs::write(format!("{prefix}-{label}.xtc"), &bytes).unwrap();
        }
        let output: Vec<_> = XtcReader::new(bytes.as_slice(), bytes.len() as u64, 100, 3)
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(output.len(), 2);
        for (a, b) in output[0]
            .positions
            .iter()
            .flatten()
            .zip(original.positions.iter().flatten())
        {
            assert!((a - b).abs() <= 0.005_001);
        }
        assert_eq!(output[0].step, Some(42));
        assert_eq!(output[0].time_ps, Some(1.25));
    }
}
#[test]
fn validation_is_transactional() {
    let mut writer = XtcWriter::new(Vec::new(), options()).unwrap();
    let mut invalid = frame(10, false);
    invalid.positions[0][0] = f64::NAN;
    assert!(matches!(
        writer.write_frame(&invalid),
        Err(XtcWriteError::Invalid(_))
    ));
    writer.write_frame(&frame(10, false)).unwrap();
    assert!(matches!(
        writer.write_frame(&frame(11, false)),
        Err(XtcWriteError::AtomCountChanged)
    ));
    let bytes = writer.into_inner();
    assert_eq!(
        XtcReader::new(bytes.as_slice(), bytes.len() as u64, 100, 3).count(),
        1
    );
    let mut writer = XtcWriter::new(
        Vec::new(),
        XtcWriteOptions {
            max_frame_bytes: 10,
            ..options()
        },
    )
    .unwrap();
    assert!(matches!(
        writer.write_frame(&frame(10, false)),
        Err(XtcWriteError::Limit)
    ));
    assert!(writer.into_inner().is_empty());
}

struct Broken;
impl std::io::Write for Broken {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::other("broken"))
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
#[test]
fn io_failures_and_unsupported_velocity_are_explicit() {
    let mut writer = XtcWriter::new(Broken, options()).unwrap();
    assert!(matches!(
        writer.write_frame(&frame(10, false)),
        Err(XtcWriteError::Io(_))
    ));
    assert!(matches!(
        writer.write_frame(&frame(10, false)),
        Err(XtcWriteError::Failed)
    ));
    let mut writer = XtcWriter::new(Vec::new(), options()).unwrap();
    let mut bad = frame(10, false);
    bad.velocities = Some(vec![[0.; 3]; 10]);
    assert!(matches!(
        writer.write_frame(&bad),
        Err(XtcWriteError::Invalid(_))
    ));
    assert!(writer.into_inner().is_empty());
}

#[test]
fn rejects_forces_without_writing() {
    let mut writer = XtcWriter::new(Vec::new(), options()).unwrap();
    let mut input = frame(10, false);
    input.forces = Some(vec![[0.; 3]; 10]);
    assert!(matches!(
        writer.write_frame(&input),
        Err(XtcWriteError::Invalid(_))
    ));
    assert!(writer.into_inner().is_empty());
}

#[test]
fn writer_limits_and_float_range() {
    let mut o = options();
    o.precision = 0.;
    assert!(matches!(
        XtcWriter::new(Vec::new(), o),
        Err(XtcWriteError::Invalid("precision"))
    ));
    let mut writer = XtcWriter::new(Vec::new(), options()).unwrap();
    let mut empty = frame(2, false);
    empty.positions.clear();
    assert!(matches!(
        writer.write_frame(&empty),
        Err(XtcWriteError::Limit)
    ));
    let mut far = frame(2, false);
    far.positions[0][0] = 1e40;
    assert!(matches!(
        writer.write_frame(&far),
        Err(XtcWriteError::Invalid("float range"))
    ));
    let mut o = options();
    o.max_frame_bytes = 40;
    let mut writer = XtcWriter::new(Vec::new(), o).unwrap();
    assert!(matches!(
        writer.write_frame(&frame(3, false)),
        Err(XtcWriteError::Limit)
    ));
    let mut o = options();
    o.max_total_bytes = 100;
    let mut writer = XtcWriter::new(Vec::new(), o).unwrap();
    assert!(matches!(
        writer.write_frame(&frame(12, false)),
        Err(XtcWriteError::Limit)
    ));
}
