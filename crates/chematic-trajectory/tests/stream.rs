use std::io::Cursor;

use chematic_trajectory::Frame;
use chematic_trajectory::bytes_io::{
    TrajectoryFormat, TrajectoryLimits, TrajectoryWriteSettings, read_frames, write_frames,
};
use chematic_trajectory::dcd::CellAngles;
use chematic_trajectory::stream::{
    ChunkedReader, FrameReader, IndexedTrajectory, StreamLimits, read_single_frame,
};

const FORMATS: [TrajectoryFormat; 3] = [
    TrajectoryFormat::Xtc,
    TrajectoryFormat::Trr,
    TrajectoryFormat::Dcd,
];

fn synthetic(atoms: usize, frames: usize, dynamics: bool) -> Vec<Frame> {
    (0..frames)
        .map(|k| Frame {
            positions: (0..atoms)
                .map(|i| {
                    [
                        i as f64 * 1.5 + 0.37 * k as f64,
                        0.25 * i as f64,
                        -1.0 + k as f64,
                    ]
                })
                .collect(),
            velocities: dynamics.then(|| vec![[0.5, -0.25, 1.0 + k as f64]; atoms]),
            forces: dynamics.then(|| vec![[10.0, -20.0, 0.5]; atoms]),
            cell: Some([[30.0, 0.0, 0.0], [0.0, 31.0, 0.0], [0.0, 0.0, 32.0]]),
            time_ps: Some(2.0 * k as f64),
            step: Some(1000 * k as i64),
        })
        .collect()
}

fn write(frames: &[Frame], format: TrajectoryFormat) -> Vec<u8> {
    write_frames(
        frames,
        format,
        &TrajectoryWriteSettings::default(),
        &TrajectoryLimits::default(),
    )
    .unwrap()
}

fn whole(bytes: &[u8], format: TrajectoryFormat) -> Vec<Frame> {
    read_frames(
        bytes,
        format,
        &TrajectoryLimits::default(),
        CellAngles::Cosines,
    )
    .unwrap()
}

fn same(a: &Frame, b: &Frame) {
    assert_eq!(format!("{a:?}"), format!("{b:?}"));
}

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!(
        "{}/tests/fixtures/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

/// Synthetic files of every format plus the MDAnalysis-written fixtures.
fn cases() -> Vec<(TrajectoryFormat, Vec<u8>)> {
    let mut out: Vec<_> = FORMATS
        .iter()
        .map(|&f| (f, write(&synthetic(12, 5, f == TrajectoryFormat::Trr), f)))
        .collect();
    out.push((
        TrajectoryFormat::Xtc,
        write(&synthetic(4, 3, false), TrajectoryFormat::Xtc),
    ));
    for name in ["mda-9.xtc", "mda-10.xtc", "mda-11.xtc", "mda-20.xtc"] {
        out.push((TrajectoryFormat::Xtc, fixture(name)));
    }
    out.push((TrajectoryFormat::Trr, fixture("mda-3frames.trr")));
    out.push((TrajectoryFormat::Dcd, fixture("mda-3frames.dcd")));
    out
}

#[test]
fn sequential_reader_matches_whole_file_reading() {
    for (format, bytes) in cases() {
        let expected = whole(&bytes, format);
        let got: Vec<Frame> = FrameReader::new(
            Cursor::new(&bytes),
            format,
            StreamLimits::default(),
            CellAngles::Cosines,
        )
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
        assert_eq!(got.len(), expected.len());
        got.iter().zip(&expected).for_each(|(a, b)| same(a, b));
    }
}

#[test]
fn indexed_reader_reads_any_frame() {
    for (format, bytes) in cases() {
        let expected = whole(&bytes, format);
        let mut t = IndexedTrajectory::open(
            Cursor::new(bytes.clone()),
            format,
            StreamLimits::default(),
            CellAngles::Cosines,
        )
        .unwrap();
        assert_eq!(t.len(), expected.len());
        assert!(!t.is_empty());
        for i in (0..expected.len()).rev() {
            same(&t.read(i).unwrap(), &expected[i]);
        }
        assert!(t.read(expected.len()).unwrap_err().contains("out of range"));
        assert_eq!(t.into_inner().into_inner(), bytes);
    }
}

#[test]
fn chunked_reader_matches_whole_file_for_any_chunk_size() {
    for (format, bytes) in cases() {
        let expected = whole(&bytes, format);
        for size in [1, 7, 64, 4096, bytes.len()] {
            let mut r = ChunkedReader::new(format, StreamLimits::default(), CellAngles::Cosines);
            let mut got = Vec::new();
            for chunk in bytes.chunks(size) {
                got.extend(r.push(chunk).unwrap());
            }
            got.extend(r.finish().unwrap());
            assert_eq!(r.frames_read(), expected.len(), "{format:?} chunk {size}");
            assert_eq!(got.len(), expected.len());
            let mut next = got[0].offset;
            for (c, e) in got.iter().zip(&expected) {
                same(&c.frame, e);
                assert_eq!(c.offset, next);
                next += c.length;
                // Each span decodes alone (DCD with the header).
                let span = &bytes[c.offset as usize..(c.offset + c.length) as usize];
                let one =
                    read_single_frame(span, format, r.dcd_header(), 1_000_000, CellAngles::Cosines)
                        .unwrap();
                same(&one, e);
            }
            assert_eq!(next as usize, bytes.len());
            assert_eq!(
                r.dcd_header().map(|h| h.len() as u64),
                (format == TrajectoryFormat::Dcd).then_some(got[0].offset)
            );
        }
    }
}

#[test]
fn chunked_reader_refuses_truncation_and_stops_after_errors() {
    for format in FORMATS {
        let bytes = write(&synthetic(12, 3, false), format);
        let mut r = ChunkedReader::new(format, StreamLimits::default(), CellAngles::Cosines);
        assert_eq!(r.push(&bytes[..bytes.len() - 3]).unwrap().len(), 2);
        assert!(r.finish().unwrap_err().contains("ends inside a frame"));
        assert!(r.push(&bytes[bytes.len() - 3..]).is_err());
        assert!(r.finish().is_err());
    }
    // A header cut short is truncation too.
    let dcd = write(&synthetic(12, 1, false), TrajectoryFormat::Dcd);
    let mut r = ChunkedReader::new(
        TrajectoryFormat::Dcd,
        StreamLimits::default(),
        CellAngles::Cosines,
    );
    assert!(r.push(&dcd[..50]).unwrap().is_empty());
    assert!(r.dcd_header().is_none());
    assert!(r.finish().is_err());
}

#[test]
fn chunked_reader_rejects_bad_data_and_limits() {
    for format in FORMATS {
        let mut r = ChunkedReader::new(format, StreamLimits::default(), CellAngles::Cosines);
        assert!(r.push(&[0x5a; 200]).is_err());
    }
    // Atom count changing between concatenated XTC files.
    let mut xtc = write(&synthetic(12, 1, false), TrajectoryFormat::Xtc);
    xtc.extend(write(&synthetic(13, 1, false), TrajectoryFormat::Xtc));
    let mut r = ChunkedReader::new(
        TrajectoryFormat::Xtc,
        StreamLimits::default(),
        CellAngles::Cosines,
    );
    assert!(r.push(&xtc).unwrap_err().contains("atom count"));
    // Frame limit.
    for format in [TrajectoryFormat::Xtc, TrajectoryFormat::Trr] {
        let bytes = write(&synthetic(12, 3, false), format);
        let limits = StreamLimits {
            max_frames: 2,
            ..StreamLimits::default()
        };
        let mut r = ChunkedReader::new(format, limits, CellAngles::Cosines);
        assert!(r.push(&bytes).unwrap_err().contains("Limit"));
    }
}

#[test]
fn chunked_dcd_ignores_bytes_after_declared_frames() {
    let mut dcd = write(&synthetic(12, 2, false), TrajectoryFormat::Dcd);
    dcd.extend([1u8; 37]);
    let mut r = ChunkedReader::new(
        TrajectoryFormat::Dcd,
        StreamLimits::default(),
        CellAngles::Cosines,
    );
    let mut n = r.push(&dcd).unwrap().len();
    n += r.finish().unwrap().len();
    assert_eq!(n, 2);
}

#[test]
fn single_frame_needs_exactly_one_frame() {
    for format in [TrajectoryFormat::Xtc, TrajectoryFormat::Trr] {
        let bytes = write(&synthetic(12, 2, false), format);
        let err = read_single_frame(&bytes, format, None, 100, CellAngles::Cosines);
        assert!(err.unwrap_err().contains("exactly one frame"));
        assert!(read_single_frame(&[], format, None, 100, CellAngles::Cosines).is_err());
    }
    let dcd = write(&synthetic(12, 1, false), TrajectoryFormat::Dcd);
    let err = read_single_frame(&dcd, TrajectoryFormat::Dcd, None, 100, CellAngles::Cosines);
    assert!(err.unwrap_err().contains("header"));
}

#[test]
fn errors_from_readers_are_reported() {
    let junk = vec![0x5au8; 300];
    for format in FORMATS {
        let seq = FrameReader::new(
            Cursor::new(&junk),
            format,
            StreamLimits::default(),
            CellAngles::Cosines,
        );
        match seq {
            Ok(mut r) => assert!(r.next().unwrap().is_err()),
            Err(e) => assert!(e.starts_with("DCD")),
        }
        assert!(
            IndexedTrajectory::open(
                Cursor::new(&junk),
                format,
                StreamLimits::default(),
                CellAngles::Cosines
            )
            .is_err()
        );
    }
}

#[test]
fn xtc_wide_coordinate_range_round_trips() {
    // A range over 2^21 units per axis needs more than 64 packed bits.
    let mut frames = synthetic(12, 2, false);
    for f in &mut frames {
        f.positions[0] = [-40_000.0, -45_000.0, -50_000.0];
        f.positions[11] = [40_000.0, 45_000.0, 50_000.0];
    }
    let bytes = write(&frames, TrajectoryFormat::Xtc);
    let back = whole(&bytes, TrajectoryFormat::Xtc);
    for (a, b) in frames.iter().zip(&back) {
        for (p, q) in a.positions.iter().zip(&b.positions) {
            for k in 0..3 {
                assert!((p[k] - q[k]).abs() < 0.01, "{p:?} {q:?}");
            }
        }
    }
}

#[test]
fn chunked_dcd_follows_the_data_not_the_header_count() {
    let bytes = write(&synthetic(12, 3, false), TrajectoryFormat::Dcd);
    let declare = |n: i32| {
        let mut b = bytes.clone();
        b[8..12].copy_from_slice(&n.to_le_bytes());
        b
    };
    let read = |b: &[u8], size: usize| -> Result<usize, String> {
        let mut r = ChunkedReader::new(
            TrajectoryFormat::Dcd,
            StreamLimits::default(),
            CellAngles::Cosines,
        );
        let mut n = 0;
        for chunk in b.chunks(size) {
            n += r.push(chunk)?.len();
        }
        Ok(n + r.finish()?.len())
    };
    for size in [5, 1 << 16] {
        assert_eq!(read(&declare(7), size).unwrap(), 3, "overstated");
        assert_eq!(read(&declare(1), size).unwrap(), 3, "understated");
        let mut junk = declare(3);
        junk.extend([0x11u8; 300]);
        assert_eq!(read(&junk, size).unwrap(), 3, "junk after declared");
        let cut = declare(3);
        assert!(
            read(&cut[..cut.len() - 5], size).is_err(),
            "cut before declared"
        );
    }
    // The sequential reader agrees.
    let seq = FrameReader::new(
        Cursor::new(declare(7)),
        TrajectoryFormat::Dcd,
        StreamLimits::default(),
        chematic_trajectory::dcd::DcdCellConvention::Auto,
    )
    .unwrap()
    .count();
    assert_eq!(seq, 3);
}
