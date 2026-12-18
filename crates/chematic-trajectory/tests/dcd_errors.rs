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
        Err(DcdError::Invalid("free atom marker"))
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
    // Opening and closing record lengths must agree.
    put(&mut bad, 92, 50);
    assert!(matches!(open(&bad), Err(DcdError::Invalid("title record"))));
    let mut bad = good.clone();
    put(&mut bad, 96, 12_501);
    assert!(matches!(open(&bad), Err(DcdError::Invalid("title size"))));
    let mut bad = good.clone();
    put(&mut bad, 96, -1);
    assert!(matches!(open(&bad), Err(DcdError::Invalid("title record"))));
    // A stale record length that both markers repeat is read by NTITLE
    // (VMD, MDAnalysis).
    let mut stale = good.clone();
    put(&mut stale, 92, 50);
    put(&mut stale, 180, 50);
    assert!(open(&stale).is_ok());
    let mut bad = good.clone();
    put(&mut bad, 96, 2);
    assert!(open(&bad).is_err());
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

/// Frame length in bytes for `dcd(.., atoms, cell, ..)`.
fn frame_len(atoms: usize, cell: bool) -> usize {
    3 * (8 + 4 * atoms) + if cell { 56 } else { 0 }
}

fn count(bytes: &[u8]) -> Result<usize, DcdError> {
    open(bytes)?.try_fold(0, |n, f| f.map(|_| n + 1))
}

#[test]
fn data_decide_the_frame_count_like_vmd() {
    // Header claims 5 frames, the data hold 2 whole frames: clean end.
    let short = dcd(2, 3, false, &[(0, 5)]);
    assert_eq!(count(&short).unwrap(), 2);
    // Header claims 1 frame, the data hold 3: all are read.
    let long = dcd(3, 3, false, &[(0, 1)]);
    assert_eq!(count(&long).unwrap(), 3);
    // After the declared frames, an incomplete or invalid frame is ignored.
    let mut tail = dcd(2, 3, false, &[(0, 2)]);
    tail.extend_from_slice(&[1, 2, 3, 4, 5, 6, 7]);
    assert_eq!(count(&tail).unwrap(), 2);
    let mut tail = dcd(2, 3, false, &[(0, 2)]);
    tail.extend_from_slice(&[9; 2]);
    assert_eq!(count(&tail).unwrap(), 2);
    // Before the declared count, a frame cut short is truncation.
    let cut = dcd(2, 3, false, &[]);
    let n = cut.len() - frame_len(3, false) / 2;
    assert!(matches!(count(&cut[..n]), Err(DcdError::Truncated)));
    let mut cut = dcd(2, 3, false, &[]);
    cut.truncate(cut.len() - frame_len(3, false) + 2);
    assert!(matches!(count(&cut), Err(DcdError::Truncated)));
    // The frame limit still applies to frames past the declared count.
    let long = dcd(3, 3, false, &[(0, 1)]);
    let mut r = DcdReader::new(&long[..], long.len() as u64, 100, 2).unwrap();
    assert!(r.next().unwrap().is_ok());
    assert!(r.next().unwrap().is_ok());
    assert!(r.next().is_none());
    // An exhausted byte budget ends at a frame boundary; a budget ending
    // inside the first marker is a limit.
    let two = dcd(2, 3, false, &[]);
    let end_of_first = two.len() - frame_len(3, false);
    let mut r = DcdReader::new(&two[..], end_of_first as u64, 100, 10).unwrap();
    assert!(r.next().unwrap().is_ok());
    assert!(r.next().is_none());
    let mut r = DcdReader::new(&two[..], end_of_first as u64 + 2, 100, 10).unwrap();
    assert!(r.next().unwrap().is_ok());
    assert!(matches!(r.next().unwrap(), Err(DcdError::Limit)));
}

fn with_cell(raw: [f64; 6]) -> DcdFrame {
    DcdFrame {
        positions: vec![[0.0; 3]],
        raw_cell: Some(raw),
    }
}

#[test]
fn cell_conventions_and_zero_cell() {
    use chematic_trajectory::dcd::DcdCellConvention as C;
    let zero = with_cell([0.0; 6]);
    for c in [C::Degrees, C::Cosines, C::CharmmShapeMatrix, C::Auto] {
        assert!(zero.cell_matrix_with(c).unwrap().is_none());
    }
    assert!(zero.to_frame(CellAngles::Cosines).unwrap().cell.is_none());
    let len = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    // Cosines (all angle slots in [-1, 1]).
    let cos = with_cell([10.0, 0.0, 11.0, 0.0, 0.0, 12.0]);
    let m = cos.cell_matrix_with(C::Auto).unwrap().unwrap();
    assert_eq!(m, cos.cell_matrix_with(C::Cosines).unwrap().unwrap());
    assert!((len(m[1]) - 11.0).abs() < 1e-12);
    // Degrees.
    let deg = with_cell([10.0, 90.0, 11.0, 90.0, 90.0, 12.0]);
    assert_eq!(
        deg.cell_matrix_with(C::Auto).unwrap(),
        deg.cell_matrix_with(C::Degrees).unwrap()
    );
    // CHARMM c36 symmetric box matrix (a negative entry).
    let raw = [30.8, 14.6, 31.8, 9.6, -2.6, 32.7];
    let h = with_cell(raw);
    let m = h.cell_matrix_with(C::Auto).unwrap().unwrap();
    assert_eq!(
        m,
        h.cell_matrix_with(C::CharmmShapeMatrix).unwrap().unwrap()
    );
    assert_eq!(
        m,
        [[30.8, 14.6, 9.6], [14.6, 31.8, -2.6], [9.6, -2.6, 32.7]]
    );
    assert!(h.cell_matrix_with(C::Cosines).is_err());
    // A slot over 180 also selects the box matrix.
    let big = with_cell([200.0, 1.0, 200.0, 1.0, 190.0, 200.0]);
    assert!(big.cell_matrix_with(C::Auto).unwrap().is_some());
    // A degenerate box matrix is refused.
    let flat = with_cell([1.0, 1.0, 1.0, 1.0, 1.0, -1.0]);
    assert!(flat.cell_matrix_with(C::CharmmShapeMatrix).is_err());
    for (name, c) in [
        ("degrees", C::Degrees),
        ("cosines", C::Cosines),
        ("charmm-matrix", C::CharmmShapeMatrix),
        ("auto", C::Auto),
    ] {
        assert_eq!(C::parse(name), Some(c));
    }
    assert_eq!(C::parse("radians"), None);
    assert_eq!(C::from(CellAngles::Degrees), C::Degrees);
    let f = h.to_frame_with(C::Auto).unwrap();
    assert_eq!(f.cell, Some(m));
}

/// Serves `data`, interrupts once, then fails with an I/O error.
struct Flaky {
    data: Vec<u8>,
    at: usize,
    interrupted: bool,
}

impl std::io::Read for Flaky {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.at < self.data.len() {
            let n = buf.len().min(self.data.len() - self.at);
            buf[..n].copy_from_slice(&self.data[self.at..self.at + n]);
            self.at += n;
            return Ok(n);
        }
        if !self.interrupted {
            self.interrupted = true;
            return Err(std::io::ErrorKind::Interrupted.into());
        }
        Err(std::io::Error::other("disk gone"))
    }
}

#[test]
fn io_errors_at_a_frame_boundary_are_reported() {
    let bytes = dcd(2, 3, false, &[]);
    let header = bytes.len() - 2 * frame_len(3, false);
    for (cut, declared) in [(header, 2i32), (header + frame_len(3, false), 1)] {
        let mut data = bytes[..cut].to_vec();
        data[8..12].copy_from_slice(&declared.to_le_bytes());
        let source = Flaky {
            data,
            at: 0,
            interrupted: false,
        };
        let mut r = DcdReader::new(source, u64::MAX, 100, 10).unwrap();
        let last = r.by_ref().last().unwrap();
        assert!(matches!(last, Err(DcdError::Io(_))), "{last:?}");
    }
}
