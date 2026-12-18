use chematic_trajectory::bytes_io::TrajectoryFormat;
use chematic_trajectory::dcd::{CellAngles, DcdReader};
use chematic_trajectory::dcd_index::DcdIndex;
use chematic_trajectory::stream::{ChunkedReader, StreamLimits, open_detected};
use std::io::Cursor;

#[test]
fn real_64bit_records_match_32bit_reference_in_both_endiannesses() {
    let files: [&[u8]; 3] = [
        include_bytes!("fixtures/mrmd_h2so4-32bit-be.dcd"),
        include_bytes!("fixtures/mrmd_h2so4-64bit-be.dcd"),
        include_bytes!("fixtures/mrmd_h2so4-64bit-le.dcd"),
    ];
    let reference: Vec<_> = DcdReader::new(files[0], files[0].len() as u64, 7, 50)
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!(reference.len(), 50);
    assert!((reference[0].positions[0][0] - 0.01394445).abs() < 1e-7);
    for &bytes in &files {
        assert_eq!(
            TrajectoryFormat::detect(&bytes[..12]),
            Some(TrajectoryFormat::Dcd)
        );
        let frames: Vec<_> = DcdReader::new(bytes, bytes.len() as u64, 7, 50)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(frames.len(), 50);
        for (actual, expected) in frames.iter().zip(&reference) {
            assert_eq!(actual.positions, expected.positions);
            assert_eq!(actual.raw_cell, expected.raw_cell);
        }
        let (format, reader) = open_detected(
            bytes,
            StreamLimits {
                max_atoms: 7,
                max_frames: 50,
            },
            CellAngles::Cosines,
        )
        .unwrap();
        assert_eq!(format, TrajectoryFormat::Dcd);
        assert_eq!(reader.map(Result::unwrap).count(), 50);
        for chunk_size in [1, 7, 64] {
            let mut chunked = ChunkedReader::new(
                TrajectoryFormat::Dcd,
                StreamLimits::default(),
                CellAngles::Cosines,
            );
            let mut out = Vec::new();
            for chunk in bytes.chunks(chunk_size) {
                out.extend(chunked.push(chunk).unwrap());
            }
            out.extend(chunked.finish().unwrap());
            assert_eq!(out.len(), 50);
            for (frame, expected) in out.iter().zip(&reference) {
                assert_eq!(frame.frame.positions, expected.positions);
            }
        }
        let mut source = Cursor::new(bytes);
        let index = DcdIndex::build(&mut source, bytes.len() as u64, 7, 50, 4096).unwrap();
        assert_eq!(index.len(), 50);
        for i in [0, 12, 49] {
            assert_eq!(
                index.read_frame(&mut source, i).unwrap().positions,
                reference[i].positions
            );
        }
    }
}

#[test]
fn truncated_and_invalid_64bit_markers_are_rejected() {
    let source = include_bytes!("fixtures/mrmd_h2so4-64bit-le.dcd");
    for cut in [1, 4, 7, 8, 40, source.len() - 1] {
        let bytes = &source[..cut];
        match DcdReader::new(bytes, source.len() as u64, 7, 50) {
            Err(_) => {}
            Ok(reader) => assert!(reader.collect::<Result<Vec<_>, _>>().is_err()),
        }
    }
    let mut bytes = source.to_vec();
    bytes[92..100].copy_from_slice(&i64::MAX.to_le_bytes());
    assert!(DcdReader::new(&bytes[..], bytes.len() as u64, 7, 50).is_err());
}
