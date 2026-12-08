use chematic_trajectory::dcd::{DcdFrame, DcdReader};
use chematic_trajectory::dcd_write::{DcdWriteError, DcdWriteOptions, DcdWriter};

fn options(has_cell: bool) -> DcdWriteOptions {
    DcdWriteOptions {
        atoms: 2,
        expected_frames: 2,
        has_cell,
        first_step: 0,
        stride: 1,
        delta_akma: 20.45483,
        max_atoms: 10,
        max_frames: 3,
        max_frame_bytes: 4096,
    }
}
fn frame(has_cell: bool) -> DcdFrame {
    DcdFrame {
        positions: vec![[1., 2., 3.], [4., 5., 6.]],
        raw_cell: has_cell.then_some([
            10.,
            100f64.to_radians().cos(),
            11.,
            80f64.to_radians().cos(),
            60f64.to_radians().cos(),
            12.,
        ]),
    }
}
#[test]
fn writes_frames_with_and_without_cell() {
    for has_cell in [true, false] {
        let mut writer = DcdWriter::new(Vec::new(), options(has_cell)).unwrap();
        writer.write_frame(&frame(has_cell)).unwrap();
        writer.write_frame(&frame(has_cell)).unwrap();
        let bytes = writer.finish().unwrap();
        if let Ok(prefix) = std::env::var("CHEMATIC_DCD_EXPORT") {
            std::fs::write(format!("{prefix}-{has_cell}.dcd"), &bytes).unwrap();
        }
        let frames: Vec<_> = DcdReader::new(bytes.as_slice(), bytes.len() as u64, 10, 3)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(frames.len(), 2);
        assert_eq!(frames[0].positions, frame(has_cell).positions);
        assert_eq!(frames[0].raw_cell, frame(has_cell).raw_cell);
    }
}
#[test]
fn validates_frames_limits_and_declared_count() {
    let mut writer = DcdWriter::new(Vec::new(), options(true)).unwrap();
    let mut bad = frame(true);
    bad.positions[0][0] = f64::NAN;
    assert!(matches!(
        writer.write_frame(&bad),
        Err(DcdWriteError::Invalid(_))
    ));
    let mut bad = frame(true);
    bad.raw_cell = Some([10., 2., 11., 0., 0., 12.]);
    assert!(matches!(
        writer.write_frame(&bad),
        Err(DcdWriteError::Invalid(_))
    ));
    writer.write_frame(&frame(true)).unwrap();
    assert!(matches!(writer.finish(), Err(DcdWriteError::FrameCount)));
    assert!(matches!(
        DcdWriter::new(
            Vec::new(),
            DcdWriteOptions {
                max_frame_bytes: 1,
                ..options(false)
            }
        ),
        Err(DcdWriteError::Limit)
    ));
}

struct FailAfterHeader(bool);
impl std::io::Write for FailAfterHeader {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        if self.0 {
            return Err(std::io::Error::other("failed"));
        }
        self.0 = true;
        Ok(data.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
#[test]
fn io_error_disables_further_writes() {
    let mut writer = DcdWriter::new(FailAfterHeader(false), options(false)).unwrap();
    assert!(matches!(
        writer.write_frame(&frame(false)),
        Err(DcdWriteError::Io(_))
    ));
    assert!(matches!(
        writer.write_frame(&frame(false)),
        Err(DcdWriteError::Failed)
    ));
    assert!(matches!(writer.finish(), Err(DcdWriteError::Failed)));
}

#[test]
fn writes_nonzero_start_and_stride_with_varying_frames() {
    let mut opts = options(true);
    opts.expected_frames = 3;
    opts.first_step = 3;
    opts.stride = 2;
    let mut writer = DcdWriter::new(Vec::new(), opts).unwrap();
    for index in 0..3 {
        let t = f64::from(index);
        let sample = DcdFrame {
            positions: vec![[1. + t, 2., 3.], [4., 5. + t, 6.]],
            raw_cell: Some([
                10. + t,
                100_f64.to_radians().cos(),
                11. + t,
                80_f64.to_radians().cos(),
                60_f64.to_radians().cos(),
                12. + t,
            ]),
        };
        writer.write_frame(&sample).unwrap();
    }
    let bytes = writer.finish().unwrap();
    assert_eq!(i32::from_le_bytes(bytes[8..12].try_into().unwrap()), 3);
    assert_eq!(i32::from_le_bytes(bytes[12..16].try_into().unwrap()), 3);
    assert_eq!(i32::from_le_bytes(bytes[16..20].try_into().unwrap()), 2);
    if let Ok(prefix) = std::env::var("CHEMATIC_DCD_EXPORT") {
        std::fs::write(format!("{prefix}-metadata.dcd"), bytes).unwrap();
    }
}

#[test]
fn constructor_and_frame_shape_refusals() {
    let mut o = options(false);
    o.atoms = 0;
    assert!(matches!(
        DcdWriter::new(Vec::new(), o),
        Err(DcdWriteError::Limit)
    ));
    let mut o = options(false);
    o.stride = 0;
    assert!(matches!(
        DcdWriter::new(Vec::new(), o),
        Err(DcdWriteError::Invalid("time metadata"))
    ));
    let mut o = options(false);
    o.expected_frames = 1;
    let mut writer = DcdWriter::new(Vec::new(), o).unwrap();
    assert!(matches!(
        writer.write_frame(&frame(true)),
        Err(DcdWriteError::Invalid("frame shape or cell presence"))
    ));
    writer.write_frame(&frame(false)).unwrap();
    assert!(matches!(
        writer.write_frame(&frame(false)),
        Err(DcdWriteError::FrameCount)
    ));
}
