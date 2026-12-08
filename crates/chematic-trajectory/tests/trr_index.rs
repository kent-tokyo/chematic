use chematic_trajectory::trr::TrrReader;
use chematic_trajectory::trr_index::{TrrIndex, TrrIndexError};
use std::io::{Cursor, Seek, SeekFrom};

#[test]
fn indexes_independent_frames_and_seeks_out_of_order() {
    let data = include_bytes!("fixtures/mda-3frames.trr");
    let sequential: Vec<_> = TrrReader::new(&data[..], data.len() as u64, 100, 3)
        .map(Result::unwrap)
        .collect();
    let mut prefixed = vec![0u8; 7];
    prefixed.extend_from_slice(data);
    let mut cursor = Cursor::new(prefixed);
    cursor.seek(SeekFrom::Start(7)).unwrap();
    let index = TrrIndex::build(&mut cursor, data.len() as u64, 100, 3).unwrap();
    assert_eq!(index.len(), 3);
    assert!(!index.is_empty());
    for i in [2, 0, 1, 2] {
        let frame = index.read_frame(&mut cursor, i).unwrap();
        assert_eq!(frame.positions, sequential[i].positions);
        assert_eq!(frame.step, sequential[i].step);
    }
    assert!(matches!(
        index.read_frame(&mut cursor, 3),
        Err(TrrIndexError::OutOfRange)
    ));
}

#[test]
fn rejects_truncated_input_and_excess_frames() {
    let data = include_bytes!("fixtures/mda-3frames.trr");
    assert!(
        TrrIndex::build(
            &mut Cursor::new(&data[..data.len() - 1]),
            data.len() as u64,
            100,
            3
        )
        .is_err()
    );
    assert!(TrrIndex::build(&mut Cursor::new(&data[..]), data.len() as u64, 100, 2).is_err());
    let index = TrrIndex::build(&mut Cursor::new(&data[..]), data.len() as u64, 100, 3).unwrap();
    assert!(index.read_frame(&mut Cursor::new(&data[..10]), 2).is_err());
}
