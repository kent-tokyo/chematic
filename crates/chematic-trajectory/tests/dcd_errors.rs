//! Refusal paths of the bounded DCD reader on hand-built little-endian files.
use chematic_trajectory::dcd::{CellAngles, DcdError, DcdFrame, DcdReader};
use chematic_trajectory::dcd_index::{DcdIndex, DcdIndexError};
use std::io::Cursor;

fn int(out: &mut Vec<u8>, v: i32) {
    out.extend_from_slice(&v.to_le_bytes());
}

/// One-title DCD; `words` overrides control-record words (index, value).
fn dcd(frames: i32, atoms: i32, cell: bool, words: &[(usize, i32)]) -> Vec<u8> {
    let mut out = Vec::new();
    int(&mut out, 84);
    out.extend_from_slice(b"CORD");
    let mut w = [0i32; 20];
    w[0] = frames;
    w[19] = 24;
    w[10] = i32::from(cell);
    for &(i, v) in words {
        w[i] = v;
    }
    for v in w {
        int(&mut out, v);
    }
    int(&mut out, 84);
    int(&mut out, 84);
    int(&mut out, 1);
    out.extend_from_slice(&[b' '; 80]);
    int(&mut out, 84);
    int(&mut out, 4);
    int(&mut out, atoms);
    int(&mut out, 4);
    for _ in 0..frames {
        if cell {
            int(&mut out, 48);
            for v in [10.0f64, 90.0, 10.0, 90.0, 90.0, 10.0] {
                out.extend_from_slice(&v.to_le_bytes());
            }
            int(&mut out, 48);
        }
        for _ in 0..3 {
            int(&mut out, atoms * 4);
            for i in 0..atoms {
                out.extend_from_slice(&(i as f32).to_le_bytes());
            }
            int(&mut out, atoms * 4);
        }
    }
    out
}

fn open(bytes: &[u8]) -> Result<DcdReader<&[u8]>, DcdError> {
    DcdReader::new(bytes, bytes.len() as u64 + 16, 100, 10)
}

fn first(bytes: &[u8]) -> Result<DcdFrame, DcdError> {
    open(bytes).unwrap().next().unwrap()
}

fn put(bytes: &mut [u8], at: usize, v: i32) {
    bytes[at..at + 4].copy_from_slice(&v.to_le_bytes());
}

#[test]
fn builder_round_trips_with_cell() {
    let bytes = dcd(2, 2, true, &[]);
    let frames: Vec<_> = open(&bytes).unwrap().map(Result::unwrap).collect();
    assert_eq!(frames.len(), 2);
    let frame = frames[0].to_frame(CellAngles::Degrees).unwrap();
    assert!(frame.cell.is_some());
    assert!(frame.velocities.is_none());
    assert!(frames[0].to_frame(CellAngles::Cosines).is_err());
    let plain = dcd(1, 2, false, &[]);
    let f = first(&plain).unwrap();
    assert!(f.cell_matrix(CellAngles::Degrees).unwrap().is_none());
    assert!(f.to_frame(CellAngles::Cosines).unwrap().cell.is_none());
}

#[test]
fn degenerate_cell_geometry_is_refused() {
    let mut bytes = dcd(1, 2, true, &[]);
    // A = 0 Å passes the angle checks but is not a valid lattice.
    bytes[200..208].copy_from_slice(&0.0f64.to_le_bytes());
    let f = first(&bytes).unwrap();
    assert!(matches!(
        f.cell_matrix(CellAngles::Degrees),
        Err(DcdError::Invalid("cell geometry"))
    ));
}

#[test]
fn header_refusals() {
    let good = dcd(1, 2, false, &[]);
    assert!(matches!(
        DcdReader::new(&good[..], 3, 100, 10),
        Err(DcdError::Limit)
    ));
    let mut bad = good.clone();
    put(&mut bad, 0, 7);
    assert!(matches!(
        open(&bad),
        Err(DcdError::Invalid("header marker"))
    ));
    let mut bad = good.clone();
    bad[4] = b'X';
    assert!(matches!(open(&bad), Err(DcdError::Invalid("header"))));
    assert!(matches!(
        DcdReader::new(&good[..], 4096, 100, 0),
        Err(DcdError::Limit)
    ));
    let fixed = dcd(1, 2, false, &[(8, 1)]);
    assert!(matches!(
        open(&fixed),
        Err(DcdError::Unsupported("fixed atoms"))
    ));
    let four = dcd(1, 2, false, &[(11, 1)]);
    assert!(matches!(
        open(&four),
        Err(DcdError::Unsupported("four-dimensional coordinates"))
    ));
    assert!(matches!(
        DcdReader::new(&good[..50], 4096, 100, 10),
        Err(DcdError::Truncated)
    ));
}

#[test]
fn title_and_atom_record_refusals() {
    let good = dcd(1, 2, false, &[]);
    let mut bad = good.clone();
    put(&mut bad, 92, 50);
    assert!(matches!(open(&bad), Err(DcdError::Invalid("title size"))));
    let mut bad = good.clone();
    put(&mut bad, 96, 2);
    assert!(matches!(open(&bad), Err(DcdError::Invalid("title record"))));
    let mut bad = good.clone();
    put(&mut bad, 184, 8);
    assert!(matches!(open(&bad), Err(DcdError::Invalid("atom marker"))));
    let mut bad = good.clone();
    put(&mut bad, 192, 8);
    assert!(matches!(open(&bad), Err(DcdError::Invalid("atom trailer"))));
    let zero = dcd(0, 0, false, &[]);
    assert!(matches!(open(&zero), Err(DcdError::Limit)));
}

#[test]
fn frame_record_refusals() {
    let good = dcd(1, 2, true, &[]);
    let mut bad = good.clone();
    put(&mut bad, 196, 40);
    assert!(matches!(first(&bad), Err(DcdError::Invalid("cell marker"))));
    let mut bad = good.clone();
    put(&mut bad, 248, 40);
    assert!(matches!(
        first(&bad),
        Err(DcdError::Invalid("cell trailer"))
    ));
    let mut bad = good.clone();
    bad[200..208].copy_from_slice(&f64::NAN.to_le_bytes());
    assert!(matches!(
        first(&bad),
        Err(DcdError::Invalid("nonfinite cell"))
    ));
    let mut bad = good.clone();
    put(&mut bad, 252, 4);
    assert!(matches!(
        first(&bad),
        Err(DcdError::Invalid("coordinate marker"))
    ));
    let mut bad = good.clone();
    put(&mut bad, 264, 4);
    assert!(matches!(
        first(&bad),
        Err(DcdError::Invalid("coordinate trailer"))
    ));
    let mut bad = good.clone();
    bad[256..260].copy_from_slice(&f32::INFINITY.to_le_bytes());
    assert!(matches!(
        first(&bad),
        Err(DcdError::Invalid("nonfinite coordinate"))
    ));
    // Budget ends before the coordinate block.
    let mut r = DcdReader::new(&good[..], 252, 100, 10).unwrap();
    assert!(matches!(r.next().unwrap(), Err(DcdError::Limit)));
    assert!(r.next().is_none());
}

#[test]
fn index_reports_size() {
    let bytes = dcd(2, 2, false, &[]);
    let mut source = Cursor::new(bytes);
    let index = DcdIndex::build(&mut source, 4096, 100, 10, 4096).unwrap();
    assert_eq!(index.len(), 2);
    assert!(!index.is_empty());
    let io: DcdIndexError = std::io::Error::other("x").into();
    assert!(matches!(io, DcdIndexError::Io(_)));
}

#[test]
fn single_byte_corruption_and_truncation_never_panic() {
    let data = dcd(2, 3, true, &[]);
    for at in 0..data.len() {
        for mask in [0x01u8, 0x80, 0xff] {
            let mut bad = data.clone();
            bad[at] ^= mask;
            if let Ok(r) = DcdReader::new(bad.as_slice(), 4096, 100, 10) {
                let _ = r.count();
            }
        }
    }
    for len in 1..data.len() {
        if let Ok(r) = DcdReader::new(&data[..len], 4096, 100, 10) {
            let _ = r.count();
        }
    }
}
