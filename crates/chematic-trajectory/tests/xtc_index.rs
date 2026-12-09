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

#[test]
fn header_scan_matches_full_index_on_every_fixture() {
    for data in [
        &include_bytes!("fixtures/mda-9.xtc")[..],
        &include_bytes!("fixtures/mda-10.xtc")[..],
        &include_bytes!("fixtures/mda-11.xtc")[..],
        &include_bytes!("fixtures/mda-20.xtc")[..],
    ] {
        let size = data.len() as u64;
        let full = XtcIndex::build(&mut Cursor::new(data), size, 20, 8).unwrap();
        let mut prefixed = vec![0; 5];
        prefixed.extend_from_slice(data);
        let mut cursor = Cursor::new(prefixed);
        cursor.seek(SeekFrom::Start(5)).unwrap();
        let fast = XtcIndex::scan(&mut cursor, size, 20, 8).unwrap();
        assert_eq!(fast.len(), full.len());
        for i in (0..fast.len()).rev() {
            let a = fast.read_frame_with_metadata(&mut cursor, i).unwrap();
            let b = full
                .read_frame_with_metadata(&mut Cursor::new(data), i)
                .unwrap();
            assert_eq!(a.frame.positions, b.frame.positions);
            assert_eq!(a.frame.step, b.frame.step);
            assert_eq!(a.precision_per_nm, b.precision_per_nm);
        }
        assert!(matches!(
            fast.read_frame(&mut cursor, fast.len()),
            Err(XtcIndexError::OutOfRange)
        ));
    }
}

#[test]
fn header_scan_refuses_truncation_limits_and_bad_padding() {
    let data = include_bytes!("fixtures/mda-20.xtc");
    let size = data.len() as u64;
    let frame = XtcIndex::scan(&mut Cursor::new(&data[..]), size, 20, 8).unwrap();
    let boundary = data.len() / frame.len();
    for cut in 1..data.len() {
        let result = XtcIndex::scan(&mut Cursor::new(&data[..cut]), size, 20, 8);
        assert_eq!(result.is_ok(), cut % boundary == 0, "cut {cut}");
    }
    assert!(XtcIndex::scan(&mut Cursor::new(&data[..]), size - 1, 20, 8).is_err());
    assert!(XtcIndex::scan(&mut Cursor::new(&data[..]), size, 20, 1).is_err());
    assert!(XtcIndex::scan(&mut Cursor::new(&data[..]), size, 19, 8).is_err());
    let empty = XtcIndex::scan(&mut Cursor::new([]), 0, 20, 4).unwrap();
    assert!(empty.is_empty());
    // Header fields are still checked.
    let mut bad = data.to_vec();
    bad[3] = 0;
    assert!(XtcIndex::scan(&mut Cursor::new(&bad[..]), size, 20, 8).is_err());
    // Declare a 71-byte payload so the final stored byte becomes padding.
    let mut padded = data.to_vec();
    padded[88..92].copy_from_slice(&71u32.to_be_bytes());
    padded[92 + 71] = 1;
    assert!(XtcIndex::scan(&mut Cursor::new(&padded[..]), size, 20, 8).is_err());
    padded[92 + 71] = 0;
    assert!(XtcIndex::scan(&mut Cursor::new(&padded[..]), size, 20, 8).is_ok());
    // The padded payload would end past a byte budget that admits its length.
    assert!(XtcIndex::scan(&mut Cursor::new(&padded[..]), 92 + 71, 20, 8).is_err());
    // Raw-float frames (at most nine atoms) still reject non-finite values.
    let mut small = include_bytes!("fixtures/mda-9.xtc").to_vec();
    small[56..60].copy_from_slice(&f32::NAN.to_be_bytes());
    let small_size = small.len() as u64;
    assert!(XtcIndex::scan(&mut Cursor::new(&small[..]), small_size, 20, 8).is_err());
    // An empty payload leaves the next "frame" inside the coordinate bytes.
    let mut empty_payload = data.to_vec();
    empty_payload[88..92].copy_from_slice(&0u32.to_be_bytes());
    assert!(XtcIndex::scan(&mut Cursor::new(&empty_payload[..]), size, 20, 8).is_err());
    // A declared payload larger than the remaining byte budget.
    let mut long = data.to_vec();
    long[88..92].copy_from_slice(&100_000u32.to_be_bytes());
    assert!(XtcIndex::scan(&mut Cursor::new(&long[..]), size, 20, 8).is_err());
}

#[test]
fn header_scan_defers_bitstream_errors_to_frame_reads() {
    let data = include_bytes!("fixtures/mda-20.xtc");
    let size = data.len() as u64;
    let mut bad = data.to_vec();
    // Corrupt every payload byte of the first frame; headers stay valid.
    let length = u32::from_be_bytes(data[88..92].try_into().unwrap()) as usize;
    for byte in &mut bad[92..92 + length] {
        *byte = 0xff;
    }
    assert!(XtcIndex::build(&mut Cursor::new(&bad[..]), size, 20, 8).is_err());
    let index = XtcIndex::scan(&mut Cursor::new(&bad[..]), size, 20, 8).unwrap();
    assert!(index.read_frame(&mut Cursor::new(&bad[..]), 0).is_err());
    assert!(index.read_frame(&mut Cursor::new(&bad[..]), 1).is_ok());
}
