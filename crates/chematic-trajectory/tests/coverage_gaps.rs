use chematic_trajectory::{
    Error, Frame, RmsfAccumulator,
    gro::{GroTrajectoryError, GroTrajectoryReader},
    lammps::{LammpsTrajectoryError, LammpsTrajectoryReader},
    rdf::{RdfAccumulator, RdfError},
    xtc_index::{XtcIndex, XtcIndexError},
    xtc_write::{XtcWriteOptions, XtcWriter},
    xyz::{XyzTrajectoryError, XyzTrajectoryReader},
};
use std::io::Cursor;

#[test]
fn rmsf_refuses_wrong_atom_count_and_empty_result() {
    let mut acc = RmsfAccumulator::new(2);
    assert!(matches!(acc.rmsf(), Err(Error::NoFrames)));
    assert!(matches!(
        acc.push(&[[0.; 3]]),
        Err(Error::AtomCountMismatch)
    ));
    assert_eq!(acc.frame_count(), 0);
}

#[test]
fn gro_refuses_non_numeric_atom_count() {
    let text = "title\nabc\n";
    let mut reader = GroTrajectoryReader::new(
        Cursor::new(text.as_bytes()),
        chematic_mol::GroParseLimits::default(),
        1 << 20,
        4,
    );
    assert!(matches!(
        reader.next(),
        Some(Err(GroTrajectoryError::InvalidCount))
    ));
}

#[test]
fn lammps_refuses_box_that_overflows_after_unit_scaling() {
    let text = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS pp pp pp\n-1e300 1e300\n0 1\n0 1\nITEM: ATOMS id x y z\n1 0.1 0 0\n";
    let mut reader =
        LammpsTrajectoryReader::new(Cursor::new(text), Default::default(), 1e10).unwrap();
    assert!(matches!(
        reader.next(),
        Some(Err(LammpsTrajectoryError::NonFiniteCoordinate))
    ));
}

#[test]
fn rdf_refuses_singular_cell() {
    let mut rdf = RdfAccumulator::new(2, &[0], &[1], 1., 2, 4).unwrap();
    let frame = Frame {
        positions: vec![[0.; 3], [1., 0., 0.]],
        velocities: None,
        forces: None,
        cell: Some([[0.; 3]; 3]),
        time_ps: None,
        step: None,
    };
    assert!(matches!(rdf.push(&frame), Err(RdfError::InvalidCell)));
}

#[test]
fn xyz_reader_ends_cleanly_and_refuses_overflowing_lattice() {
    let plain = "1\nfirst\nC 0 0 0\n1\nsecond\nC 1 0 0\n";
    let mut reader = XyzTrajectoryReader::new(Cursor::new(plain), false, Default::default());
    assert!(reader.next().unwrap().is_ok());
    assert!(reader.next().unwrap().is_ok());
    assert!(reader.next().is_none());
    let extended =
        "1\nLattice=\"1e308 0 0 0 1e308 0 0 0 1e400\" Properties=species:S:1:pos:R:3\nC 0 0 0\n";
    let mut reader = XyzTrajectoryReader::new(Cursor::new(extended), true, Default::default());
    let result = reader.next().unwrap();
    assert!(result.is_err(), "{result:?}");
    if let Err(XyzTrajectoryError::NonFiniteCell) = result {
        assert!(reader.next().is_none());
    }
}

fn xtc_frame(scale: f64) -> Frame {
    Frame {
        positions: (0..20)
            .map(|i| {
                [
                    (i * i) as f64 * scale,
                    (i * 7 % 5) as f64 * scale,
                    i as f64 * scale,
                ]
            })
            .collect(),
        velocities: None,
        forces: None,
        cell: Some([[100., 0., 0.], [0., 100., 0.], [0., 0., 100.]]),
        time_ps: Some(0.),
        step: Some(0),
    }
}

#[test]
fn xtc_index_detects_frame_length_change() {
    let options = XtcWriteOptions {
        precision: 1000.,
        max_atoms: 20,
        max_frames: 4,
        max_frame_bytes: 1 << 16,
        max_total_bytes: 1 << 20,
    };
    let mut writer = XtcWriter::new(Vec::new(), options).unwrap();
    writer.write_frame(&xtc_frame(3.1)).unwrap();
    let long = writer.into_inner();
    let mut writer = XtcWriter::new(Vec::new(), options).unwrap();
    writer.write_frame(&xtc_frame(0.)).unwrap();
    let short = writer.into_inner();
    assert!(short.len() < long.len());
    let mut data = long.clone();
    data.extend_from_slice(&short);
    let index = XtcIndex::build(&mut Cursor::new(&data[..]), data.len() as u64, 20, 4).unwrap();
    let mut changed = short.clone();
    changed.extend_from_slice(&long);
    assert!(matches!(
        index.read_frame(&mut Cursor::new(changed), 0),
        Err(XtcIndexError::SourceChanged)
    ));
}

#[test]
fn line_readers_refuse_carriage_returns_that_fill_the_line_cap() {
    let limits = chematic_mol::GroParseLimits::default();
    let text = format!("{}\r\rmore\n", "x".repeat(limits.max_line_len));
    let mut reader = GroTrajectoryReader::new(Cursor::new(text.as_bytes()), limits, 1 << 20, 4);
    assert!(matches!(
        reader.next(),
        Some(Err(GroTrajectoryError::Limit))
    ));

    use chematic_trajectory::dlpoly_stream::{HistoryStream, HistoryStreamError};
    let text = format!("{}\r\rmore\n0 0 1\n", "x".repeat(4096));
    let result = HistoryStream::new(
        std::io::BufReader::new(Cursor::new(text.into_bytes())),
        chematic_mol::DlpolyHistoryLimits::default(),
        1 << 20,
        1.,
        1.,
    );
    assert!(matches!(result, Err(HistoryStreamError::Limit)));
}
