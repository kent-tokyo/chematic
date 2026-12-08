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
