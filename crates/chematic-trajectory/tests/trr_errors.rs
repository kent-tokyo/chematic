//! TRR header and value refusals on writer output with targeted corruption.
use chematic_trajectory::trr::{TrrError, TrrFrame, TrrReader};
use chematic_trajectory::trr_write::{Precision, TrrWriter};

fn frame(atoms: usize, cell: bool) -> TrrFrame {
    TrrFrame {
        positions: Some(vec![[1., 2., 3.]; atoms]),
        velocities: None,
        forces: None,
        cell: cell.then_some([[10., 0., 0.], [0., 10., 0.], [0., 0., 10.]]),
        virial: None,
        pressure: None,
        step: 1,
        time_ps: 0.5,
        lambda: 0.,
    }
}

fn bytes(frames: &[TrrFrame]) -> Vec<u8> {
    let mut w = TrrWriter::new(Vec::new(), Precision::Single, 10, 10, 4096, 1 << 16);
    for f in frames {
        w.write_frame(f).unwrap();
    }
    w.into_inner()
}

fn put(data: &mut [u8], at: usize, v: i32) {
    data[at..at + 4].copy_from_slice(&v.to_be_bytes());
}

fn first(data: &[u8]) -> Result<TrrFrame, TrrError> {
    TrrReader::new(data, 1 << 16, 10, 10).next().unwrap()
}

#[test]
fn precision_is_inferred_from_vectors_without_a_cell() {
    let data = bytes(&[frame(2, false)]);
    let f = first(&data).unwrap();
    assert!(f.cell.is_none());
    let common = f.to_frame().unwrap();
    assert!(common.forces.is_none());
    // No cell and no vectors: precision cannot be inferred.
    let mut bad = data.clone();
    put(&mut bad, 52, 0);
    assert!(matches!(
        first(&bad),
        Err(TrrError::Invalid("missing precision"))
    ));
    let mut bad = data.clone();
    put(&mut bad, 52, 2 * 3 * 2);
    assert!(matches!(first(&bad), Err(TrrError::Invalid("precision"))));
}

#[test]
fn header_refusals() {
    let data = bytes(&[frame(2, true)]);
    let mut bad = data.clone();
    put(&mut bad, 4, 14);
    assert!(matches!(first(&bad), Err(TrrError::Invalid("version"))));
    let mut bad = data.clone();
    put(&mut bad, 24, -1);
    assert!(matches!(
        first(&bad),
        Err(TrrError::Invalid("negative block size"))
    ));
    let mut bad = data.clone();
    put(&mut bad, 64, -1);
    assert!(matches!(
        first(&bad),
        Err(TrrError::Invalid("negative atom count"))
    ));
    let mut bad = data.clone();
    bad[76..80].copy_from_slice(&f32::NAN.to_be_bytes());
    assert!(matches!(
        first(&bad),
        Err(TrrError::Invalid("nonfinite metadata"))
    ));
    let mut bad = data.clone();
    bad[84..88].copy_from_slice(&f32::INFINITY.to_be_bytes());
    assert!(matches!(
        first(&bad),
        Err(TrrError::Invalid("nonfinite value"))
    ));
}

#[test]
fn frame_count_and_atom_count_limits() {
    let data = bytes(&[frame(2, true), frame(2, true)]);
    let mut r = TrrReader::new(data.as_slice(), 1 << 16, 10, 1);
    assert!(r.next().unwrap().is_ok());
    assert!(matches!(r.next().unwrap(), Err(TrrError::Limit)));
    assert!(r.next().is_none());
    let mut changed = bytes(&[frame(2, true)]);
    changed.extend(bytes(&[frame(3, true)]));
    let mut r = TrrReader::new(changed.as_slice(), 1 << 16, 10, 10);
    assert!(r.next().unwrap().is_ok());
    assert!(matches!(r.next().unwrap(), Err(TrrError::AtomCountChanged)));
}

#[test]
fn single_byte_corruption_and_truncation_never_panic() {
    let full = || {
        let mut f = frame(3, true);
        f.velocities = Some(vec![[0.1, 0.2, 0.3]; 3]);
        f.forces = Some(vec![[1., 2., 3.]; 3]);
        f
    };
    let data = bytes(&[full(), full()]);
    for at in 0..data.len() {
        for mask in [0x01u8, 0x80, 0xff] {
            let mut bad = data.clone();
            bad[at] ^= mask;
            let _ = TrrReader::new(bad.as_slice(), 1 << 16, 10, 10).count();
        }
    }
    for len in 1..data.len() {
        let mut r = TrrReader::new(&data[..len], 1 << 16, 10, 10);
        let _ = r.next();
        let _ = r.next();
    }
}

struct Flaky {
    data: Vec<u8>,
    at: usize,
    interrupted: bool,
    fail_at: usize,
}
impl std::io::Read for Flaky {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if !self.interrupted {
            self.interrupted = true;
            return Err(std::io::ErrorKind::Interrupted.into());
        }
        if self.at >= self.fail_at {
            return Err(std::io::Error::other("disk"));
        }
        let n = buf
            .len()
            .min(self.data.len() - self.at)
            .min(self.fail_at - self.at);
        buf[..n].copy_from_slice(&self.data[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

#[test]
fn interrupted_reads_retry_and_io_errors_surface() {
    use chematic_trajectory::xdr::XdrError;
    let data = bytes(&[frame(2, true)]);
    for fail_at in [0, 10] {
        let source = Flaky {
            data: data.clone(),
            at: 0,
            interrupted: false,
            fail_at,
        };
        let mut r = TrrReader::new(source, 1 << 16, 10, 10);
        assert!(matches!(
            r.next().unwrap(),
            Err(TrrError::Xdr(XdrError::Io(_)))
        ));
    }
    let io: chematic_trajectory::trr_index::TrrIndexError = std::io::Error::other("x").into();
    assert!(matches!(
        io,
        chematic_trajectory::trr_index::TrrIndexError::Io(_)
    ));
    let io: chematic_trajectory::xtc_index::XtcIndexError = std::io::Error::other("x").into();
    assert!(matches!(
        io,
        chematic_trajectory::xtc_index::XtcIndexError::Io(_)
    ));
}
