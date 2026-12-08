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

#[test]
fn indexed_reads_preserve_each_frames_optional_precision() {
    let compressed = include_bytes!("fixtures/mda-20.xtc");
    let mut data = compressed.to_vec();
    data.extend_from_slice(compressed);
    let second_copy_precision = compressed.len() + 56;
    data[second_copy_precision..second_copy_precision + 4].copy_from_slice(&500_f32.to_be_bytes());
    let expected: Vec<_> = {
        let mut reader = XtcReader::new(&data[..], data.len() as u64, 20, 8);
        std::iter::from_fn(|| reader.next_with_metadata())
            .map(Result::unwrap)
            .collect()
    };
    let mut cursor = Cursor::new(&data[..]);
    let index = XtcIndex::build(&mut cursor, data.len() as u64, 20, 8).unwrap();
    assert_eq!(index.len(), expected.len());
    let altered = expected.len() / 2;
    assert_eq!(expected[altered].precision_per_nm, Some(500.));
    for i in [altered, 0, expected.len() - 1, altered] {
        let actual = index.read_frame_with_metadata(&mut cursor, i).unwrap();
        assert_eq!(actual.precision_per_nm, expected[i].precision_per_nm);
        assert_eq!(actual.frame.positions, expected[i].frame.positions);
        assert_eq!(
            index.read_frame(&mut cursor, i).unwrap().positions,
            actual.frame.positions
        );
    }
    assert!(matches!(
        index.read_frame_with_metadata(&mut cursor, expected.len()),
        Err(XtcIndexError::OutOfRange)
    ));
    let raw = include_bytes!("fixtures/mda-9.xtc");
    let mut raw_cursor = Cursor::new(&raw[..]);
    let raw_index = XtcIndex::build(&mut raw_cursor, raw.len() as u64, 9, 10).unwrap();
    assert!(!raw_index.is_empty());
    assert_eq!(
        raw_index
            .read_frame_with_metadata(&mut raw_cursor, 0)
            .unwrap()
            .precision_per_nm,
        None
    );
}
