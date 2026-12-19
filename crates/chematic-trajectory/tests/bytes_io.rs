use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    SourceFieldLoss, TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings, TrrSourceField,
    read_frames, read_frames_with_source_losses, write_frames,
};
use chematic_trajectory::dcd::CellAngles;

fn frames(n: usize, forces: bool) -> Vec<Frame> {
    (0..2)
        .map(|k| Frame {
            positions: (0..n)
                .map(|i| [i as f64 * 1.5 + k as f64, 0.25 * i as f64, -1.0])
                .collect(),
            velocities: forces.then(|| vec![[0.5, -0.25, 1.0]; n]),
            forces: forces.then(|| vec![[10.0, -20.0, 0.5]; n]),
            cell: Some([[20.0, 0.0, 0.0], [0.0, 21.0, 0.0], [0.0, 0.0, 22.0]]),
            time_ps: Some(k as f64 * 2.0),
            step: Some(k as i64 * 1000),
        })
        .collect()
}

fn roundtrip(f: &[Frame], format: TrajectoryFormat) -> Vec<Frame> {
    let limits = TrajectoryLimits::default();
    let bytes = write_frames(f, format, &TrajectoryWriteSettings::default(), &limits).unwrap();
    read_frames(&bytes, format, &limits, CellAngles::Cosines).unwrap()
}

fn close(a: &[[f64; 3]], b: &[[f64; 3]], tol: f64) {
    assert_eq!(a.len(), b.len());
    for (p, q) in a.iter().zip(b) {
        for k in 0..3 {
            assert!((p[k] - q[k]).abs() <= tol, "{p:?} vs {q:?}");
        }
    }
}

#[test]
fn trr_keeps_positions_velocities_forces_cell_step_time() {
    let src = frames(12, true);
    let back = roundtrip(&src, TrajectoryFormat::Trr);
    for (a, b) in src.iter().zip(&back) {
        close(&a.positions, &b.positions, 1e-5);
        close(
            a.velocities.as_ref().unwrap(),
            b.velocities.as_ref().unwrap(),
            1e-5,
        );
        close(a.forces.as_ref().unwrap(), b.forces.as_ref().unwrap(), 1e-5);
        close(&a.cell.unwrap(), &b.cell.unwrap(), 1e-5);
        assert_eq!((a.step, a.time_ps), (b.step, b.time_ps));
    }
}

#[test]
fn reports_trr_source_fields_omitted_by_common_frames() {
    use chematic_trajectory::trr::TrrFrame;
    use chematic_trajectory::trr_write::{Precision, TrrWriter};
    let mut writer = TrrWriter::new(Vec::new(), Precision::Double, 10, 3, 100_000, 100_000);
    let mut frame = TrrFrame::from_frame(&frames(2, true)[0], 0.0).unwrap();
    frame.virial = Some([[1.0; 3]; 3]);
    writer.write_frame(&frame).unwrap();
    frame.virial = None;
    frame.pressure = Some([[2.0; 3]; 3]);
    frame.lambda = 0.5;
    writer.write_frame(&frame).unwrap();
    let bytes = writer.into_inner();
    let limits = TrajectoryLimits::default();
    let (parsed, losses) =
        read_frames_with_source_losses(&bytes, TrajectoryFormat::Trr, &limits, CellAngles::Cosines)
            .unwrap();
    assert_eq!(parsed.len(), 2);
    close(&parsed[0].positions, &frames(2, true)[0].positions, 1e-12);
    assert_eq!(
        losses,
        vec![
            SourceFieldLoss {
                frame_index: 0,
                field: TrrSourceField::Lambda
            },
            SourceFieldLoss {
                frame_index: 0,
                field: TrrSourceField::Virial
            },
            SourceFieldLoss {
                frame_index: 1,
                field: TrrSourceField::Lambda
            },
            SourceFieldLoss {
                frame_index: 1,
                field: TrrSourceField::Pressure
            },
        ]
    );
    assert!(
        read_frames_with_source_losses(
            &bytes[..bytes.len() - 1],
            TrajectoryFormat::Trr,
            &limits,
            CellAngles::Cosines
        )
        .is_err()
    );
    let xtc = write_frames(
        &frames(3, false),
        TrajectoryFormat::Xtc,
        &TrajectoryWriteSettings::default(),
        &limits,
    )
    .unwrap();
    let (_, losses) =
        read_frames_with_source_losses(&xtc, TrajectoryFormat::Xtc, &limits, CellAngles::Cosines)
            .unwrap();
    assert!(losses.is_empty());
}

#[test]
fn xtc_and_dcd_keep_positions_and_cell() {
    let src = frames(12, false);
    let xtc = roundtrip(&src, TrajectoryFormat::Xtc);
    let dcd = roundtrip(&src, TrajectoryFormat::Dcd);
    for (a, (x, d)) in src.iter().zip(xtc.iter().zip(&dcd)) {
        close(&a.positions, &x.positions, 0.006); // 0.001 nm quantization
        close(&a.positions, &d.positions, 1e-5);
        close(&a.cell.unwrap(), &x.cell.unwrap(), 1e-5);
        close(&a.cell.unwrap(), &d.cell.unwrap(), 1e-5);
        assert_eq!(a.step, x.step);
        assert_eq!(d.step, None);
    }
}

#[test]
fn refuses_data_the_format_cannot_store_and_bad_input() {
    let limits = TrajectoryLimits::default();
    let settings = TrajectoryWriteSettings::default();
    let with_forces = frames(3, true);
    for format in [TrajectoryFormat::Xtc, TrajectoryFormat::Dcd] {
        assert!(write_frames(&with_forces, format, &settings, &limits).is_err());
    }
    assert!(write_frames(&[], TrajectoryFormat::Trr, &settings, &limits).is_err());
    let few = TrajectoryLimits {
        max_frames: 1,
        ..limits
    };
    assert!(write_frames(&frames(3, false), TrajectoryFormat::Xtc, &settings, &few).is_err());
    let tiny = TrajectoryLimits {
        max_bytes: 3,
        ..limits
    };
    for format in [
        TrajectoryFormat::Xtc,
        TrajectoryFormat::Trr,
        TrajectoryFormat::Dcd,
    ] {
        assert!(read_frames(b"garbage", format, &limits, CellAngles::Cosines).is_err());
        assert!(read_frames(b"garbage", format, &tiny, CellAngles::Cosines).is_err());
    }
    let mut bad_cell = frames(3, false);
    bad_cell[0].cell = Some([[0.0; 3]; 3]);
    assert!(write_frames(&bad_cell, TrajectoryFormat::Dcd, &settings, &limits).is_err());
    let mut no_step = frames(3, false);
    no_step[0].step = None;
    no_step[0].time_ps = None;
    assert!(write_frames(&no_step, TrajectoryFormat::Trr, &settings, &limits).is_err());
    let double = TrajectoryWriteSettings {
        trr_double: true,
        ..settings
    };
    let bytes = write_frames(&frames(3, true), TrajectoryFormat::Trr, &double, &limits).unwrap();
    assert_eq!(
        read_frames(&bytes, TrajectoryFormat::Trr, &limits, CellAngles::Cosines)
            .unwrap()
            .len(),
        2
    );
    let bad_header = TrajectoryWriteSettings {
        dcd_stride: 0,
        xtc_precision: -1.0,
        ..settings
    };
    for format in [TrajectoryFormat::Xtc, TrajectoryFormat::Dcd] {
        assert!(write_frames(&frames(12, false), format, &bad_header, &limits).is_err());
    }
    let mut mixed = frames(3, false);
    mixed[1].positions.pop();
    for format in [
        TrajectoryFormat::Xtc,
        TrajectoryFormat::Trr,
        TrajectoryFormat::Dcd,
    ] {
        assert!(write_frames(&mixed, format, &settings, &limits).is_err());
    }
    assert_eq!(TrajectoryFormat::parse("XTC"), Some(TrajectoryFormat::Xtc));
    assert_eq!(TrajectoryFormat::parse("trr"), Some(TrajectoryFormat::Trr));
    assert_eq!(TrajectoryFormat::parse("dcd"), Some(TrajectoryFormat::Dcd));
    assert_eq!(TrajectoryFormat::parse("pdb"), None);
}

#[test]
fn dcd_refuses_rotated_cell_but_keeps_standard_triclinic_cell() {
    use chematic_trajectory::bytes_io::DCD_CELL_ORIENTATION;
    let limits = TrajectoryLimits::default();
    let settings = TrajectoryWriteSettings::default();
    // Reported input: the cell [[0,10,0],[-20,0,0],[0,0,30]] is a 90° rotation
    // of a 10 x 20 x 30 box; the two atoms are 2 Å apart through the boundary.
    let rotated = vec![Frame {
        positions: vec![[0., 0., 0.], [0., 8., 0.]],
        velocities: None,
        forces: None,
        cell: Some([[0., 10., 0.], [-20., 0., 0.], [0., 0., 30.]]),
        time_ps: Some(0.),
        step: Some(0),
    }];
    assert_eq!(
        write_frames(&rotated, TrajectoryFormat::Dcd, &settings, &limits).unwrap_err(),
        DCD_CELL_ORIENTATION
    );
    for format in [TrajectoryFormat::Xtc, TrajectoryFormat::Trr] {
        let back = roundtrip(&rotated, format);
        let cell = back[0].cell.unwrap();
        let d = chematic_trajectory::periodic::minimum_image(
            cell,
            back[0].positions[0],
            back[0].positions[1],
        )
        .unwrap();
        assert!((d.iter().map(|x| x * x).sum::<f64>().sqrt() - 2.).abs() < 1e-3);
    }
    // A triclinic cell already in the standard orientation still round-trips.
    let lattice = chematic_crystal::Lattice::from_parameters(10., 12., 14., 80., 95., 110.)
        .unwrap()
        .matrix();
    let mut triclinic = rotated.clone();
    triclinic[0].cell = Some(lattice);
    let back = roundtrip(&triclinic, TrajectoryFormat::Dcd);
    let cell = back[0].cell.unwrap();
    for (x, y) in cell.iter().flatten().zip(lattice.iter().flatten()) {
        assert!((x - y).abs() < 1e-3, "{cell:?} vs {lattice:?}");
    }
    // A cell that is only mirrored (b with negative y) is refused as well.
    let mut mirrored = rotated.clone();
    mirrored[0].cell = Some([[10., 0., 0.], [0., -20., 0.], [0., 0., 30.]]);
    assert!(write_frames(&mirrored, TrajectoryFormat::Dcd, &settings, &limits).is_err());
}

#[test]
fn detects_and_streams_binary_formats_without_losing_header() {
    use chematic_trajectory::stream::{StreamLimits, open_detected};
    use std::io::Cursor;
    let original = frames(3, false);
    for format in [
        TrajectoryFormat::Xtc,
        TrajectoryFormat::Trr,
        TrajectoryFormat::Dcd,
    ] {
        let bytes = write_frames(
            &original,
            format,
            &TrajectoryWriteSettings::default(),
            &TrajectoryLimits::default(),
        )
        .unwrap();
        assert_eq!(TrajectoryFormat::detect(&bytes), Some(format));
        let (detected, reader) = open_detected(
            Cursor::new(bytes),
            StreamLimits::default(),
            CellAngles::Cosines,
        )
        .unwrap();
        assert_eq!(detected, format);
        let decoded: Vec<_> = reader.collect::<Result<_, _>>().unwrap();
        assert_eq!(decoded.len(), original.len());
        for (expected, actual) in original.iter().zip(decoded.iter()) {
            close(&expected.positions, &actual.positions, 0.006);
        }
    }
    assert_eq!(TrajectoryFormat::detect(b"garbage!"), None);
    assert_eq!(
        TrajectoryFormat::detect(&[84, 0, 0, 0, b'C', b'O', b'R', b'D']),
        Some(TrajectoryFormat::Dcd)
    );
    assert_eq!(
        TrajectoryFormat::detect(&[0, 0, 0, 84, b'C', b'O', b'R', b'D']),
        Some(TrajectoryFormat::Dcd)
    );
    assert!(
        open_detected(
            Cursor::new(b"short"),
            StreamLimits::default(),
            CellAngles::Cosines
        )
        .is_err()
    );
}

#[test]
fn dcd_metadata_loss_is_reported_and_checked_write_refuses_it() {
    use chematic_trajectory::bytes_io::{
        LostFrameMetadata, MetadataLoss, metadata_losses, write_frames_lossless_metadata,
    };
    let frames = frames(3, false);
    let losses = metadata_losses(&frames, TrajectoryFormat::Dcd);
    assert_eq!(losses.len(), 4);
    assert_eq!(
        losses[0],
        MetadataLoss {
            frame_index: 0,
            field: LostFrameMetadata::Step
        }
    );
    assert_eq!(
        losses[1],
        MetadataLoss {
            frame_index: 0,
            field: LostFrameMetadata::Time
        }
    );
    assert!(metadata_losses(&frames, TrajectoryFormat::Xtc).is_empty());
    assert!(metadata_losses(&frames, TrajectoryFormat::Trr).is_empty());
    assert!(
        write_frames_lossless_metadata(
            &frames,
            TrajectoryFormat::Dcd,
            &TrajectoryWriteSettings::default(),
            &TrajectoryLimits::default()
        )
        .is_err()
    );
    let mut without_metadata = frames;
    for frame in &mut without_metadata {
        frame.step = None;
        frame.time_ps = None;
    }
    assert!(
        write_frames_lossless_metadata(
            &without_metadata,
            TrajectoryFormat::Dcd,
            &TrajectoryWriteSettings::default(),
            &TrajectoryLimits::default()
        )
        .is_ok()
    );
}

#[test]
fn whole_file_read_supports_charmm_shape_and_auto() {
    use chematic_trajectory::bytes_io::read_frames_with_convention;
    use chematic_trajectory::dcd::{DcdCellConvention, DcdFrame};
    use chematic_trajectory::dcd_write::{DcdWriteOptions, DcdWriter};
    let options = DcdWriteOptions {
        atoms: 1,
        expected_frames: 1,
        has_cell: true,
        first_step: 0,
        stride: 1,
        delta_akma: 1.0,
        max_atoms: 10,
        max_frames: 10,
        max_frame_bytes: 4096,
    };
    let mut writer = DcdWriter::new(Vec::new(), options).unwrap();
    writer
        .write_frame(&DcdFrame {
            positions: vec![[0.0; 3]],
            raw_cell: Some([30.0, 0.0, 31.0, 0.0, 0.0, 32.0]),
        })
        .unwrap();
    let mut bytes = writer.finish().unwrap();
    let before: Vec<u8> = [30.0_f64, 0.0, 31.0, 0.0, 0.0, 32.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    let after: Vec<u8> = [30.0_f64, -2.0, 31.0, 3.0, 4.0, 32.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    let offset = bytes
        .windows(before.len())
        .position(|v| v == before)
        .unwrap();
    bytes[offset..offset + after.len()].copy_from_slice(&after);
    let limits = TrajectoryLimits::default();
    assert!(read_frames(&bytes, TrajectoryFormat::Dcd, &limits, CellAngles::Cosines).is_err());
    let expected = [[30.0, -2.0, 3.0], [-2.0, 31.0, 4.0], [3.0, 4.0, 32.0]];
    for convention in [
        DcdCellConvention::CharmmShapeMatrix,
        DcdCellConvention::Auto,
    ] {
        let frames =
            read_frames_with_convention(&bytes, TrajectoryFormat::Dcd, &limits, convention)
                .unwrap();
        assert_eq!(frames[0].cell, Some(expected));
    }
}
