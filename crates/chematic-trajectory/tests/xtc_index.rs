use chematic_trajectory::{
    xtc::XtcReader,
    xtc_index::{XtcIndex, XtcIndexError},
};
use std::io::{Cursor, Seek, SeekFrom};
#[test]
fn seeks_independent_compressed_frames_out_of_order() {
    let data = include_bytes!("fixtures/mda-20.xtc");
    let sequential: Vec<_> = XtcReader::new(&data[..], data.len() as u64, 20, 4)
        .map(Result::unwrap)
        .collect();
    let mut bytes = vec![0; 7];
    bytes.extend_from_slice(data);
    let mut cursor = Cursor::new(bytes);
    cursor.seek(SeekFrom::Start(7)).unwrap();
    let index = XtcIndex::build(&mut cursor, data.len() as u64, 20, 4).unwrap();
    assert_eq!(index.len(), sequential.len());
    assert!(!index.is_empty());
    for i in [2, 0, 1, 2] {
        let frame = index.read_frame(&mut cursor, i).unwrap();
        assert_eq!(frame.positions, sequential[i].positions);
        assert_eq!(frame.step, sequential[i].step);
    }
    assert!(matches!(
        index.read_frame(&mut cursor, index.len()),
        Err(XtcIndexError::OutOfRange)
    ));
}
#[test]
fn rejects_truncation_frame_limits_and_changed_source() {
    let data = include_bytes!("fixtures/mda-20.xtc");
    assert!(
        XtcIndex::build(
            &mut Cursor::new(&data[..data.len() - 1]),
            data.len() as u64,
            20,
            4
        )
        .is_err()
    );
    assert!(XtcIndex::build(&mut Cursor::new(&data[..]), data.len() as u64, 20, 1).is_err());
    let index = XtcIndex::build(&mut Cursor::new(&data[..]), data.len() as u64, 20, 4).unwrap();
    assert!(index.read_frame(&mut Cursor::new(&data[..10]), 1).is_err());
    let empty = XtcIndex::build(&mut Cursor::new([]), 0, 20, 4).unwrap();
    assert!(empty.is_empty());
}
