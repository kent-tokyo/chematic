use chematic_mol::{
    DlpolyHistory, DlpolyHistoryAtom, DlpolyHistoryFrame, DlpolyHistoryLimits, write_dlpoly_history,
};
use chematic_trajectory::dlpoly_stream::{HistoryStream, HistoryStreamError};
use std::io::{BufReader, Cursor};

fn fixture() -> String {
    let atom = |index, x| DlpolyHistoryAtom {
        name: if index == 1 { "O" } else { "H" }.into(),
        index,
        mass: 1.,
        charge: 0.,
        position: [x, 0., 0.],
        velocity: Some([x, 0., 0.]),
        force: Some([x, 1., 0.]),
    };
    let frame = |step, atoms| DlpolyHistoryFrame {
        step,
        timestep: 0.1,
        cell_vectors: Some([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]),
        atoms,
    };
    write_dlpoly_history(&DlpolyHistory {
        title: "fixture".into(),
        keytrj: 2,
        imcon: 2,
        atom_count: 2,
        frames: vec![
            frame(5, vec![atom(2, 2.), atom(1, 1.)]),
            frame(6, vec![atom(1, 3.), atom(2, 4.)]),
        ],
    })
    .unwrap()
}

#[test]
fn streams_multiple_frames_preserving_ids_units_and_source_force() {
    let input = fixture();
    let reader = HistoryStream::new(
        BufReader::new(Cursor::new(input.as_bytes())),
        DlpolyHistoryLimits::default(),
        input.len() as u64,
        10.,
        2.,
    )
    .unwrap();
    let frames: Vec<_> = reader.map(Result::unwrap).collect();
    assert_eq!(frames.len(), 2);
    assert_eq!(frames[0].frame.positions, [[10., 0., 0.], [20., 0., 0.]]);
    assert_eq!(frames[1].frame.positions, [[30., 0., 0.], [40., 0., 0.]]);
    assert_eq!(
        frames[0].frame.velocities.as_ref().unwrap()[0],
        [2., 0., 0.]
    );
    assert_eq!(frames[0].source.atoms[0].force, Some([2., 1., 0.]));
    assert_eq!(frames[1].frame.step, Some(6));
    assert_eq!(frames[1].frame.time_ps, None);
}

#[test]
fn detects_truncation_identity_changes_and_limits() {
    let input = fixture();
    let changed = input.replacen("O                1", "X                1", 1);
    assert_ne!(changed, input);
    let mut reader = HistoryStream::new(
        Cursor::new(changed),
        DlpolyHistoryLimits::default(),
        10000,
        1.,
        1.,
    )
    .unwrap();
    assert!(reader.next().unwrap().is_ok());
    assert!(matches!(
        reader.next().unwrap(),
        Err(HistoryStreamError::IdentityChanged)
    ));
    assert!(reader.next().is_none());
    let mut reader = HistoryStream::new(
        Cursor::new(input.as_bytes()),
        DlpolyHistoryLimits {
            max_frames: 1,
            ..DlpolyHistoryLimits::default()
        },
        10000,
        1.,
        1.,
    )
    .unwrap();
    assert!(reader.next().unwrap().is_ok());
    assert!(matches!(
        reader.next().unwrap(),
        Err(HistoryStreamError::Limit)
    ));
    let partial = &input[..input.len() - 4];
    let mut reader = HistoryStream::new(
        Cursor::new(partial),
        DlpolyHistoryLimits::default(),
        10000,
        1.,
        1.,
    )
    .unwrap();
    assert!(reader.next().unwrap().is_ok());
    assert!(reader.next().unwrap().is_err());
}

#[test]
fn rejects_blank_middle_records_and_bounds_input() {
    let input = fixture();
    let separated = input.replacen("timestep", "\n  \ntimestep", 1);
    let mut reader = HistoryStream::new(
        Cursor::new(separated),
        DlpolyHistoryLimits::default(),
        10000,
        1.,
        1.,
    )
    .unwrap();
    assert!(matches!(
        reader.next().unwrap(),
        Err(HistoryStreamError::BlankRecord)
    ));
    assert!(reader.next().is_none());
    let mut reader = HistoryStream::new(
        Cursor::new(input.as_bytes()),
        DlpolyHistoryLimits::default(),
        (input.len() - 1) as u64,
        1.,
        1.,
    )
    .unwrap();
    assert!(reader.next().unwrap().is_ok());
    assert!(matches!(
        reader.next().unwrap(),
        Err(HistoryStreamError::Limit)
    ));
    let limited = DlpolyHistoryLimits {
        max_input_bytes: 100,
        ..DlpolyHistoryLimits::default()
    };
    let mut reader =
        HistoryStream::new(Cursor::new(input.as_bytes()), limited, 10000, 1., 1.).unwrap();
    assert!(matches!(
        reader.next().unwrap(),
        Err(HistoryStreamError::Limit)
    ));
}

#[test]
fn existing_history_fixture_matches_materialized_parser() {
    let input = include_str!("../../../validation/dlpoly_history/two-frames.HISTORY");
    let expected = chematic_mol::parse_dlpoly_history(input).unwrap();
    let frames: Vec<_> = HistoryStream::new(
        Cursor::new(input),
        DlpolyHistoryLimits::default(),
        input.len() as u64,
        1.,
        1.,
    )
    .unwrap()
    .map(Result::unwrap)
    .collect();
    assert_eq!(frames.len(), expected.frames.len());
    for (actual, original) in frames.iter().zip(expected.frames) {
        assert_eq!(actual.source, original);
    }
    assert_eq!(frames[0].frame.positions[0], [0.123456, -2.345678, 0.0]);
    assert_eq!(frames[1].frame.step, Some(20));
}
