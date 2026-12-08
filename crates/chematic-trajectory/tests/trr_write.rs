use chematic_trajectory::trr::{TrrFrame, TrrReader};
use chematic_trajectory::trr_write::{Precision, TrrWriteError, TrrWriter};
use std::io::{self, Write};

fn frame() -> TrrFrame {
    TrrFrame {
        positions: Some(vec![[1., 2., 3.], [4., 5., 6.]]),
        velocities: Some(vec![[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]]),
        forces: Some(vec![[1., -2., 3.], [4., 5., 6.]]),
        cell: Some([[10., 0., 0.], [1., 11., 0.], [0., 0., 12.]]),
        virial: None,
        pressure: None,
        step: 42,
        time_ps: 1.25,
        lambda: 0.5,
    }
}

#[test]
fn single_and_double_roundtrip_and_external_fixture() {
    for (p, label) in [(Precision::Single, "single"), (Precision::Double, "double")] {
        let mut w = TrrWriter::new(Vec::new(), p, 10, 2, 4096, 8192);
        w.write_frame(&frame()).unwrap();
        w.write_frame(&frame()).unwrap();
        let bytes = w.into_inner();
        if let Ok(prefix) = std::env::var("CHEMATIC_TRR_EXPORT") {
            std::fs::write(format!("{prefix}-{label}.trr"), &bytes).unwrap();
        }
        let frames: Vec<_> = TrrReader::new(bytes.as_slice(), 8192, 10, 2)
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(frames.len(), 2);
        assert_eq!(frames[0].step, 42);
        for (actual, expected) in frames[0]
            .positions
            .as_ref()
            .unwrap()
            .iter()
            .flatten()
            .zip(frame().positions.unwrap().iter().flatten())
        {
            assert!((actual - expected).abs() < 1e-6);
        }
        for (actual, expected) in frames[0]
            .forces
            .as_ref()
            .unwrap()
            .iter()
            .flatten()
            .zip(frame().forces.unwrap().iter().flatten())
        {
            assert!((actual - expected).abs() < 1e-6);
        }
    }
}

#[test]
fn rejects_invalid_frames_before_writing_and_respects_limits() {
    let mut w = TrrWriter::new(Vec::new(), Precision::Single, 5, 1, 4096, 4096);
    let mut bad = frame();
    bad.positions.as_mut().unwrap()[0][0] = f64::NAN;
    assert!(matches!(
        w.write_frame(&bad),
        Err(TrrWriteError::Invalid(_))
    ));
    w.write_frame(&frame()).unwrap();
    assert!(matches!(w.write_frame(&frame()), Err(TrrWriteError::Limit)));
    let data = w.into_inner();
    assert_eq!(TrrReader::new(data.as_slice(), 4096, 5, 5).count(), 1);
    let mut w = TrrWriter::new(Vec::new(), Precision::Double, 5, 1, 20, 4096);
    assert!(matches!(w.write_frame(&frame()), Err(TrrWriteError::Limit)));
    assert!(w.into_inner().is_empty());
}

struct Broken;
impl Write for Broken {
    fn write(&mut self, _: &[u8]) -> io::Result<usize> {
        Err(io::Error::other("broken"))
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
#[test]
fn io_error_poisoning_prevents_retry() {
    let mut w = TrrWriter::new(Broken, Precision::Single, 5, 2, 4096, 8192);
    assert!(matches!(w.write_frame(&frame()), Err(TrrWriteError::Io(_))));
    assert!(matches!(
        w.write_frame(&frame()),
        Err(TrrWriteError::Failed)
    ));
}

#[test]
fn writer_shape_limits_and_single_precision_range() {
    let mut w = TrrWriter::new(Vec::new(), Precision::Single, 1, 2, 4096, 8192);
    assert!(matches!(w.write_frame(&frame()), Err(TrrWriteError::Limit)));
    let mut w = TrrWriter::new(Vec::new(), Precision::Single, 10, 3, 4096, 8192);
    let mut uneven = frame();
    uneven.velocities = Some(vec![[0.; 3]]);
    assert!(matches!(
        w.write_frame(&uneven),
        Err(TrrWriteError::Invalid("vector lengths"))
    ));
    let mut huge = frame();
    huge.time_ps = 1e300;
    assert!(matches!(
        w.write_frame(&huge),
        Err(TrrWriteError::Invalid("single precision overflow"))
    ));
    w.write_frame(&frame()).unwrap();
    let mut three = frame();
    three.positions = Some(vec![[0.; 3]; 3]);
    three.velocities = None;
    three.forces = None;
    assert!(matches!(
        w.write_frame(&three),
        Err(TrrWriteError::AtomCountChanged)
    ));
}
