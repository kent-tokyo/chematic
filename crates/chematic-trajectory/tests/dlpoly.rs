use chematic_mol::{DlpolyHistory, DlpolyHistoryAtom, DlpolyHistoryFrame};
use chematic_trajectory::dlpoly::{HistoryError, HistoryFrames};

fn atom(name: &str, index: usize, x: f64) -> DlpolyHistoryAtom {
    DlpolyHistoryAtom {
        name: name.into(),
        index,
        mass: 1.,
        charge: 0.,
        position: [x, 0., 0.],
        velocity: Some([x, 0., 0.]),
        force: Some([x, 0., 0.]),
    }
}
fn history() -> DlpolyHistory {
    DlpolyHistory {
        title: "fixture".into(),
        keytrj: 2,
        imcon: 2,
        atom_count: 2,
        frames: vec![
            DlpolyHistoryFrame {
                step: 5,
                timestep: 0.1,
                cell_vectors: Some([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]),
                atoms: vec![atom("H", 2, 2.), atom("O", 1, 1.)],
            },
            DlpolyHistoryFrame {
                step: 6,
                timestep: 0.1,
                cell_vectors: Some([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]),
                atoms: vec![atom("O", 1, 3.), atom("H", 2, 4.)],
            },
        ],
    }
}

#[test]
fn matches_ids_converts_units_and_keeps_source_metadata() {
    let source = history();
    let frames: Vec<_> = HistoryFrames::new(&source, 10., 2.)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!(frames[0].frame.positions, [[10., 0., 0.], [20., 0., 0.]]);
    assert_eq!(frames[1].frame.positions, [[30., 0., 0.], [40., 0., 0.]]);
    assert_eq!(
        frames[0].frame.velocities.as_ref().unwrap()[0],
        [2., 0., 0.]
    );
    assert_eq!(frames[0].frame.cell.unwrap()[0][0], 100.);
    assert_eq!(frames[0].frame.time_ps, None);
    assert_eq!(frames[0].frame.step, Some(5));
    assert_eq!(frames[0].source.atoms[0].force, Some([2., 0., 0.]));
}

#[test]
fn rejects_bad_units_identity_changes_and_invalid_source() {
    let mut source = history();
    assert!(matches!(
        HistoryFrames::new(&source, 0., 1.),
        Err(HistoryError::InvalidUnits)
    ));
    source.frames[1].atoms[0].name = "X".into();
    let mut frames = HistoryFrames::new(&source, 1., 1.).unwrap();
    assert!(frames.next().unwrap().is_ok());
    assert!(matches!(
        frames.next().unwrap(),
        Err(HistoryError::IdentityChanged)
    ));
    assert!(frames.next().is_none());
    source.frames[0].atoms[0].index = 1;
    assert!(matches!(
        HistoryFrames::new(&source, 1., 1.),
        Err(HistoryError::InvalidSource(_))
    ));
}
