use chematic_trajectory::{
    dcd::DcdReader,
    dcd_index::{DcdIndex, DcdIndexError},
};
use std::io::Cursor;

#[test]
fn seek_frames_in_prefixed_independent_fixture() {
    let bytes = include_bytes!("fixtures/mda-3frames.dcd");
    let expected: Vec<_> = DcdReader::new(&bytes[..], bytes.len() as u64, 100, 3)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    let mut data = vec![42; 7];
    data.extend_from_slice(bytes);
    let mut cursor = Cursor::new(data);
    cursor.set_position(7);
    let index = DcdIndex::build(&mut cursor, bytes.len() as u64, 100, 3, 1024).unwrap();
    assert_eq!(index.len(), 3);
    for i in [2, 0, 1] {
        let frame = index.read_frame(&mut cursor, i).unwrap();
        assert_eq!(frame.positions, expected[i].positions);
        assert_eq!(frame.raw_cell, expected[i].raw_cell);
    }
    assert!(matches!(
        index.read_frame(&mut cursor, 3),
        Err(DcdIndexError::OutOfRange)
    ));
    let truncated_len = cursor.get_ref().len() - 1;
    cursor.get_mut().truncate(truncated_len);
    assert!(index.read_frame(&mut cursor, 2).is_err());
}

#[test]
fn enforces_scan_limits_and_detects_truncation() {
    let bytes = include_bytes!("fixtures/mda-3frames.dcd");
    assert!(matches!(
        DcdIndex::build(&mut Cursor::new(bytes), 4096, 100, 3, 10),
        Err(DcdIndexError::Limit)
    ));
    assert!(DcdIndex::build(&mut Cursor::new(bytes), 4096, 100, 2, 1024).is_err());
    assert!(
        DcdIndex::build(
            &mut Cursor::new(&bytes[..bytes.len() - 1]),
            4096,
            100,
            3,
            1024
        )
        .is_err()
    );
}

#[test]
fn indexed_access_retains_original_control_header() {
    use chematic_trajectory::dcd::DcdByteOrder;
    let mut bytes = include_bytes!("fixtures/mda-3frames.dcd").to_vec();
    bytes[12..16].copy_from_slice(&3_i32.to_le_bytes());
    bytes[16..20].copy_from_slice(&2_i32.to_le_bytes());
    let mut prefixed = vec![42; 7];
    prefixed.extend_from_slice(&bytes);
    let mut cursor = Cursor::new(prefixed);
    cursor.set_position(7);
    let index = DcdIndex::build(&mut cursor, bytes.len() as u64, 100, 3, 1024).unwrap();
    assert_eq!(index.header().byte_order(), DcdByteOrder::Little);
    assert_eq!(index.header().first_step(), 3);
    assert_eq!(index.header().step_interval(), 2);
    assert_eq!(index.header().raw(), &bytes[4..88]);
    for frame in [2, 0, 1] {
        assert_eq!(
            index
                .read_frame(&mut cursor, frame)
                .unwrap()
                .positions
                .len(),
            12
        );
        assert_eq!(index.header().raw(), &bytes[4..88]);
    }
}
