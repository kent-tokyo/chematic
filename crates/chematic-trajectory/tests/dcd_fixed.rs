use chematic_trajectory::bytes_io::TrajectoryFormat;
use chematic_trajectory::dcd::{CellAngles, DcdReader};
use chematic_trajectory::dcd_index::DcdIndex;
use chematic_trajectory::stream::{
    ChunkedReader, StreamLimits, open_detected, read_single_frame,
    read_single_frame_with_dcd_reference,
};
use std::io::Cursor;

#[test]
fn fixed_atoms_match_chemfiles_in_stream_chunks_and_index() {
    let files: [&[u8]; 3] = [
        include_bytes!("fixtures/chemfiles-fixed-atoms.dcd"),
        include_bytes!("fixtures/chemfiles-fixed-atoms-64-le.dcd"),
        include_bytes!("fixtures/chemfiles-fixed-atoms-64-be.dcd"),
    ];
    let oracle: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/chemfiles-fixed-atoms.json")).unwrap();
    let expected = oracle["positions_angstrom"].as_array().unwrap();
    for &bytes in &files {
        let frames: Vec<_> = DcdReader::new(bytes, bytes.len() as u64, 12, 10)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(frames.len(), 10);
        for (frame, reference) in frames.iter().zip(expected) {
            for (position, expected) in frame.positions.iter().zip(reference.as_array().unwrap()) {
                for axis in 0..3 {
                    assert!(
                        (position[axis] - expected[axis].as_f64().unwrap()).abs() < 1e-7,
                        "actual {position:?}, expected {expected}"
                    );
                }
            }
        }
        let (_, stream) = open_detected(
            bytes,
            StreamLimits {
                max_atoms: 12,
                max_frames: 10,
            },
            CellAngles::Cosines,
        )
        .unwrap();
        for (actual, expected) in stream.zip(&frames) {
            assert_eq!(actual.unwrap().positions, expected.positions);
        }
        for size in [1, 7, 64, bytes.len()] {
            let mut reader = ChunkedReader::new(
                TrajectoryFormat::Dcd,
                StreamLimits {
                    max_atoms: 12,
                    max_frames: 10,
                },
                CellAngles::Cosines,
            );
            let mut actual = Vec::new();
            for chunk in bytes.chunks(size) {
                actual.extend(reader.push(chunk).unwrap());
            }
            actual.extend(
                reader
                    .finish()
                    .unwrap_or_else(|e| panic!("chunk size {size}, count {}: {e}", actual.len())),
            );
            assert_eq!(actual.len(), frames.len());
            let later = &actual[3];
            let range = later.offset as usize..(later.offset + later.length) as usize;
            let header = reader.dcd_header().unwrap();
            assert!(
                read_single_frame(
                    &bytes[range.clone()],
                    TrajectoryFormat::Dcd,
                    Some(header),
                    12,
                    CellAngles::Cosines
                )
                .is_err()
            );
            let reconstructed = read_single_frame_with_dcd_reference(
                &bytes[range],
                TrajectoryFormat::Dcd,
                Some(header),
                12,
                CellAngles::Cosines,
                Some(&frames[0].positions),
            )
            .unwrap();
            assert_eq!(reconstructed.positions, frames[3].positions);
            for (a, b) in actual.iter().zip(&frames) {
                assert_eq!(a.frame.positions, b.positions);
            }
        }
        let mut source = Cursor::new(bytes);
        let index = DcdIndex::build(&mut source, bytes.len() as u64, 12, 10, 4096).unwrap();
        assert_eq!(index.len(), 10);
        for i in [9, 0, 1, 7] {
            assert_eq!(
                index.read_frame(&mut source, i).unwrap().positions,
                frames[i].positions
            );
        }
    }
}

#[test]
fn malformed_fixed_indices_are_rejected() {
    let source = include_bytes!("fixtures/chemfiles-fixed-atoms.dcd");
    // Free index record starts at byte 436 and contains 1-based indices.
    for invalid in [0_i32, 13, -1] {
        let mut data = source.to_vec();
        data[440..444].copy_from_slice(&invalid.to_le_bytes());
        assert!(DcdReader::new(&data[..], data.len() as u64, 12, 10).is_err());
    }
    let mut duplicate = source.to_vec();
    duplicate[444..448].copy_from_slice(&7_i32.to_le_bytes());
    assert!(DcdReader::new(&duplicate[..], duplicate.len() as u64, 12, 10).is_err());
    for cut in [436, 438, 450, 467, source.len() - 1] {
        match DcdReader::new(&source[..cut], source.len() as u64, 12, 10) {
            Err(_) => {}
            Ok(reader) => assert!(reader.collect::<Result<Vec<_>, _>>().is_err()),
        }
    }
}
