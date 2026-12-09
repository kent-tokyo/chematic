use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings, read_frames, write_frames,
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
