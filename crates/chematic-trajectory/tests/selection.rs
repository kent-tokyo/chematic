use chematic_trajectory::{
    Error, Frame,
    selection::{AtomSelection, SelectionStreamError},
};

fn frame() -> Frame {
    Frame {
        positions: vec![[1., 2., 3.], [4., 5., 6.], [7., 8., 9.]],
        velocities: Some(vec![[10., 0., 0.], [20., 0., 0.], [30., 0., 0.]]),
        forces: Some(vec![[11., 0., 0.], [21., 0., 0.], [31., 0., 0.]]),
        cell: Some([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]),
        time_ps: Some(2.5),
        step: Some(7),
    }
}

#[test]
fn projects_all_arrays_in_requested_order_and_keeps_metadata() {
    let selection = AtomSelection::new(3, vec![2, 0]).unwrap();
    assert_eq!(selection.indices(), &[2, 0]);
    let input = frame();
    let output = selection.project(&input).unwrap();
    assert_eq!(
        output.positions,
        vec![input.positions[2], input.positions[0]]
    );
    assert_eq!(
        output.velocities.unwrap(),
        vec![[30., 0., 0.], [10., 0., 0.]]
    );
    assert_eq!(output.forces.unwrap(), vec![[31., 0., 0.], [11., 0., 0.]]);
    assert_eq!(
        (output.cell, output.time_ps, output.step),
        (input.cell, input.time_ps, input.step)
    );
}

#[test]
fn rejects_bad_selection_and_frame_data() {
    assert_eq!(
        AtomSelection::new(3, vec![]).unwrap_err(),
        Error::EmptySelection
    );
    assert_eq!(
        AtomSelection::new(3, vec![0, 0]).unwrap_err(),
        Error::InvalidSelection
    );
    assert_eq!(
        AtomSelection::new(3, vec![3]).unwrap_err(),
        Error::InvalidSelection
    );
    let selection = AtomSelection::new(3, vec![0]).unwrap();
    let mut bad = frame();
    bad.forces.as_mut().unwrap().pop();
    assert_eq!(
        selection.project(&bad).unwrap_err(),
        Error::AtomCountMismatch
    );
    bad = frame();
    bad.positions[2][1] = f64::NAN;
    assert_eq!(
        selection.project(&bad).unwrap_err(),
        Error::NonFiniteCoordinate
    );
    bad = frame();
    bad.time_ps = Some(f64::INFINITY);
    assert_eq!(
        selection.project(&bad).unwrap_err(),
        Error::NonFiniteCoordinate
    );
}

#[test]
fn stream_is_lazy_and_keeps_input_and_projection_errors_distinct() {
    use std::cell::Cell;
    let consumed = Cell::new(0);
    let selection = AtomSelection::new(3, vec![1]).unwrap();
    let mut bad = frame();
    bad.positions.pop();
    let frames = vec![Ok(frame()), Err("read error"), Ok(bad), Ok(frame())];
    let mut selected = selection.frames(
        frames
            .into_iter()
            .inspect(|_| consumed.set(consumed.get() + 1)),
    );
    assert_eq!(consumed.get(), 0);
    assert_eq!(
        selected.next().unwrap().unwrap().positions,
        vec![[4., 5., 6.]]
    );
    assert_eq!(consumed.get(), 1);
    assert!(matches!(
        selected.next().unwrap(),
        Err(SelectionStreamError::Input("read error"))
    ));
    assert!(matches!(
        selected.next().unwrap(),
        Err(SelectionStreamError::Projection(Error::AtomCountMismatch))
    ));
    assert!(selected.next().unwrap().is_ok());
    assert!(selected.next().is_none());
}

#[test]
fn projects_a_streaming_trr_reader() {
    use chematic_trajectory::{
        bytes_io::{TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings, write_frames},
        dcd::CellAngles,
        stream::{FrameReader, StreamLimits},
    };
    let mut second = frame();
    second.step = Some(8);
    second.positions[2][0] = 12.;
    let bytes = write_frames(
        &[frame(), second],
        TrajectoryFormat::Trr,
        &TrajectoryWriteSettings::default(),
        &TrajectoryLimits::default(),
    )
    .unwrap();
    let reader = FrameReader::new(
        bytes.as_slice(),
        TrajectoryFormat::Trr,
        StreamLimits::default(),
        CellAngles::Cosines,
    )
    .unwrap();
    let projected: Vec<_> = AtomSelection::new(3, vec![2, 0])
        .unwrap()
        .frames(reader)
        .collect::<Result<_, _>>()
        .unwrap();
    assert_eq!(projected.len(), 2);
    assert!((projected[0].positions[0][0] - 7.).abs() < 1e-5);
    assert!((projected[1].positions[0][0] - 12.).abs() < 1e-5);
    assert!((projected[0].velocities.as_ref().unwrap()[0][0] - 30.).abs() < 1e-5);
    assert!((projected[0].forces.as_ref().unwrap()[1][0] - 11.).abs() < 1e-5);
    assert_eq!((projected[0].step, projected[1].step), (Some(7), Some(8)));
}
